// SPDX-License-Identifier: MIT OR Apache-2.0
use wgpu::{util::DeviceExt, *};
pub struct Backend {
    device: Device,
    queue: Queue,
    pipe: ComputePipeline,
    pub name: String,
}
impl Backend {
    pub fn connect() -> Result<Self, String> {
        let instance = Instance::new(&InstanceDescriptor {
            backends: Backends::VULKAN | Backends::METAL,
            ..Default::default()
        });
        let a = pollster::block_on(instance.request_adapter(&RequestAdapterOptions {
            power_preference: PowerPreference::HighPerformance,
            ..Default::default()
        }))
        .map_err(|e| e.to_string())?;
        let info = a.get_info();
        if info.device_type == DeviceType::Cpu {
            return Err("software adapter".into());
        }
        let mut desc = DeviceDescriptor::default();
        let available = a.limits();
        desc.required_limits.max_storage_buffer_binding_size =
            available.max_storage_buffer_binding_size.min(512 << 20);
        desc.required_limits.max_buffer_size = available.max_buffer_size.min(1024 << 20);
        let (device, queue) =
            pollster::block_on(a.request_device(&desc)).map_err(|e| e.to_string())?;
        let module = device.create_shader_module(ShaderModuleDescriptor {
            label: None,
            source: ShaderSource::Wgsl(include_str!("h8.wgsl").into()),
        });
        let pipe = device.create_compute_pipeline(&ComputePipelineDescriptor {
            label: None,
            layout: None,
            module: &module,
            entry_point: Some("main"),
            compilation_options: Default::default(),
            cache: None,
        });
        Ok(Self {
            device,
            queue,
            pipe,
            name: format!("{} {:?}", info.name, info.backend),
        })
    }
    pub fn capacity(&self) -> (usize, usize) {
        let limits = self.device.limits();
        (
            limits.max_storage_buffer_binding_size as usize,
            limits.max_buffer_size as usize,
        )
    }
    pub fn apply(
        &self,
        n: [usize; 3],
        u: &[f64],
        e: &[f64],
        k: &[f64],
        runs: usize,
    ) -> (Vec<f32>, f64) {
        let d = &self.device;
        let init = |v: &[f64]| {
            d.create_buffer_init(&util::BufferInitDescriptor {
                label: None,
                contents: bytemuck::cast_slice(&v.iter().map(|a| *a as f32).collect::<Vec<_>>()),
                usage: BufferUsages::STORAGE,
            })
        };
        let sz = u.len() as u64 * 4;
        let empty = |usage| {
            d.create_buffer(&BufferDescriptor {
                label: None,
                size: sz,
                usage,
                mapped_at_creation: false,
            })
        };
        let bufs = [
            init(u),
            init(e),
            init(k),
            empty(BufferUsages::STORAGE | BufferUsages::COPY_SRC),
            d.create_buffer_init(&util::BufferInitDescriptor {
                label: None,
                contents: bytemuck::cast_slice(&[n[0] as u32, n[1] as u32, n[2] as u32, 0]),
                usage: BufferUsages::UNIFORM,
            }),
        ];
        self.product(&self.pipe, &bufs, u.len(), runs)
    }
    fn product(
        &self,
        pipe: &ComputePipeline,
        bufs: &[Buffer],
        length: usize,
        runs: usize,
    ) -> (Vec<f32>, f64) {
        assert!(runs > 0);
        let d = &self.device;
        let sz = length as u64 * 4;
        let empty = |usage| {
            d.create_buffer(&BufferDescriptor {
                label: None,
                size: sz,
                usage,
                mapped_at_creation: false,
            })
        };
        let staging = empty(BufferUsages::COPY_DST | BufferUsages::MAP_READ);
        let bind = d.create_bind_group(&BindGroupDescriptor {
            label: None,
            layout: &pipe.get_bind_group_layout(0),
            entries: &bufs
                .iter()
                .enumerate()
                .map(|(i, b)| BindGroupEntry {
                    binding: i as u32,
                    resource: b.as_entire_binding(),
                })
                .collect::<Vec<_>>(),
        });
        let go = |reps| {
            let mut enc = d.create_command_encoder(&Default::default());
            {
                let mut pass = enc.begin_compute_pass(&Default::default());
                pass.set_pipeline(pipe);
                pass.set_bind_group(0, &bind, &[]);
                for _ in 0..reps {
                    pass.dispatch_workgroups((length as u32 / 3).div_ceil(128), 1, 1)
                }
            }
            enc.copy_buffer_to_buffer(&bufs[3], 0, &staging, 0, sz);
            self.queue.submit([enc.finish()]);
            d.poll(PollType::Wait).unwrap();
        };
        go(1);
        let start = std::time::Instant::now();
        go(runs);
        let dt = start.elapsed().as_secs_f64() / runs as f64;
        staging.slice(..).map_async(MapMode::Read, |r| r.unwrap());
        d.poll(PollType::Wait).unwrap();
        let data = bytemuck::cast_slice(&staging.slice(..).get_mapped_range()).to_vec();
        (data, dt)
    }
}

pub struct ResidentResult {
    pub displacement: Vec<f32>,
    pub cells: Vec<[f32; 4]>,
    pub stats: Vec<[f32; 6]>,
}
impl Backend {
    /// Structured cantilever benchmark with two or more independent load vectors.
    /// Fixed x=0, half volume, beta=2. No host round trips between outer updates.
    pub fn resident(
        &self,
        n: [usize; 3],
        k: &[f64],
        loads: &[Vec<f64>],
        cg: usize,
        updates: usize,
    ) -> ResidentResult {
        self.from_density(n, k, loads, cg, updates, &vec![0.5; n.iter().product()])
    }
    /// Restart at prescribed unprojected cell densities, including correction solves.
    pub fn from_density(
        &self,
        n: [usize; 3],
        k: &[f64],
        loads: &[Vec<f64>],
        cg: usize,
        updates: usize,
        rho: &[f32],
    ) -> ResidentResult {
        assert_eq!(rho.len(), n.iter().product::<usize>());
        assert!(rho.iter().all(|x| (0.0..=1.0).contains(x)));
        let d = &self.device;
        let rhs = loads.len();
        let count = n.iter().product::<usize>();
        let nd = n.map(|i| i + 1).iter().product::<usize>() * 3;
        assert!(count > 0 && rhs > 0 && k.len() == 576 && loads.iter().all(|v| v.len() == nd));
        let module = d.create_shader_module(ShaderModuleDescriptor {
            label: None,
            source: ShaderSource::Wgsl(include_str!("resident.wgsl").into()),
        });
        let data: Vec<_> = loads
            .iter()
            .flatten()
            .flat_map(|&x| [0., 0., 0., 0., 0., x as f32])
            .collect();
        let weights = rho.iter().map(|&r| [r, 0., 0., 0.]).collect::<Vec<_>>();
        let ke: Vec<_> = k.iter().map(|x| *x as f32).collect();
        let control = vec![[0f32; 6]; rhs];
        let dims = [n[0] as u32, n[1] as u32, n[2] as u32, rhs as u32];
        let storage = BufferUsages::STORAGE | BufferUsages::COPY_SRC;
        let init = |contents: &[u8], usage| {
            d.create_buffer_init(&util::BufferInitDescriptor {
                label: None,
                contents,
                usage,
            })
        };
        let bufs = [
            init(bytemuck::cast_slice(&data), storage),
            init(bytemuck::cast_slice(&weights), storage),
            init(bytemuck::cast_slice(&ke), storage),
            init(bytemuck::cast_slice(&control), storage),
            init(bytemuck::cast_slice(&dims), BufferUsages::UNIFORM),
            init(&vec![0u8; 8 * rhs * nd.div_ceil(128).min(4096)], storage),
        ];
        let size = bufs[0].size() + bufs[1].size() + bufs[3].size();
        let read = d.create_buffer(&BufferDescriptor {
            label: None,
            size,
            usage: BufferUsages::MAP_READ | BufferUsages::COPY_DST,
            mapped_at_creation: false,
        });
        let layout = d.create_bind_group_layout(&BindGroupLayoutDescriptor {
            label: None,
            entries: &(0..6)
                .map(|binding| BindGroupLayoutEntry {
                    binding,
                    visibility: ShaderStages::COMPUTE,
                    ty: BindingType::Buffer {
                        ty: if binding == 4 {
                            BufferBindingType::Uniform
                        } else {
                            BufferBindingType::Storage {
                                read_only: binding == 2,
                            }
                        },
                        has_dynamic_offset: false,
                        min_binding_size: None,
                    },
                    count: None,
                })
                .collect::<Vec<_>>(),
        });
        let pl = d.create_pipeline_layout(&PipelineLayoutDescriptor {
            label: None,
            bind_group_layouts: &[&layout],
            push_constant_ranges: &[],
        });
        let pipes: Vec<_> = (0..14)
            .map(|i| {
                d.create_compute_pipeline(&ComputePipelineDescriptor {
                    label: None,
                    layout: Some(&pl),
                    module: &module,
                    entry_point: Some("main"),
                    compilation_options: PipelineCompilationOptions {
                        constants: &[("stage", i as f64)],
                        ..Default::default()
                    },
                    cache: None,
                })
            })
            .collect();
        let bind = d.create_bind_group(&BindGroupDescriptor {
            label: None,
            layout: &layout,
            entries: &bufs
                .iter()
                .enumerate()
                .map(|(i, b)| BindGroupEntry {
                    binding: i as u32,
                    resource: b.as_entire_binding(),
                })
                .collect::<Vec<_>>(),
        });
        let mut enc = d.create_command_encoder(&Default::default());
        {
            let mut pass = enc.begin_compute_pass(&Default::default());
            pass.set_bind_group(0, &bind, &[]);
            let mut run = |i: usize| {
                if matches!(i, 2 | 4 | 6) {
                    pass.set_pipeline(&pipes[if i == 4 { 13 } else { 12 }]);
                    pass.dispatch_workgroups(nd.div_ceil(128).min(4096) as u32, rhs as u32, 1);
                }
                pass.set_pipeline(&pipes[i]);
                let nx = match i {
                    2 | 4 | 6 | 10 => 1,
                    1..=7 => (nd / 3).div_ceil(128),
                    _ => count.div_ceil(128),
                };
                pass.dispatch_workgroups(
                    nx as u32,
                    if (1..=7).contains(&i) { rhs as u32 } else { 1 },
                    1,
                )
            };
            for step in 0..=updates {
                for i in [0, 1, 2, 7] {
                    run(i)
                }
                for _ in 0..cg {
                    for i in 3..=7 {
                        run(i)
                    }
                }
                run(8);
                run(9);
                if step < updates {
                    run(10);
                    run(11)
                }
            }
        }
        let mut cursor = 0;
        for i in [0, 1, 3] {
            enc.copy_buffer_to_buffer(&bufs[i], 0, &read, cursor, bufs[i].size());
            cursor += bufs[i].size()
        }
        self.queue.submit([enc.finish()]);
        let (tx, rx) = std::sync::mpsc::sync_channel(1);
        read.slice(..).map_async(MapMode::Read, move |r| {
            let _ = tx.send(r);
        });
        // Large jobs may exceed a single backend wait interval.
        loop {
            d.poll(PollType::Poll).unwrap();
            match rx.recv_timeout(std::time::Duration::from_millis(2)) {
                Ok(r) => {
                    r.expect("resident result map");
                    break;
                }
                Err(std::sync::mpsc::RecvTimeoutError::Timeout) => continue,
                Err(_) => panic!("device callback lost"),
            }
        }
        let bytes = read.slice(..).get_mapped_range();
        let (dofs, tail) = bytes.split_at(data.len() * 4);
        let (cells, stats) = tail.split_at(weights.len() * 16);
        ResidentResult {
            displacement: bytemuck::cast_slice::<u8, f32>(dofs)
                .chunks_exact(6)
                .map(|v| v[0])
                .collect(),
            cells: bytemuck::cast_slice(cells).to_vec(),
            stats: bytemuck::cast_slice(stats).to_vec(),
        }
    }
}

/// Regular Hex8 cells, grouped by coarse then fine brick. No dense index table.
pub struct Active {
    pub coordinates: Vec<[u32; 3]>,
    nodes: Vec<[u32; 8]>,
    incident: Vec<[u32; 8]>,
    weights: Vec<f32>,
}
impl Active {
    pub fn new(mut cells: Vec<([u32; 3], f32)>) -> Self {
        use std::collections::BTreeMap;
        assert!(!cells.is_empty() && cells.len() < u32::MAX as usize);
        cells.sort_by_key(|(p, _)| (p.map(|a| a >> 5), p.map(|a| a >> 2), *p));
        let mut ids = BTreeMap::new();
        let mut a = Self {
            coordinates: vec![],
            nodes: vec![],
            incident: vec![],
            weights: vec![],
        };
        for (i, (p, w)) in cells.into_iter().enumerate() {
            assert!(w.is_finite() && w > 0.);
            let mut row = [0; 8];
            for (j, out) in row.iter_mut().enumerate() {
                let q = std::array::from_fn(|k| p[k].checked_add(((j >> k) & 1) as u32).unwrap());
                let id = *ids.entry(q).or_insert_with(|| {
                    a.coordinates.push(q);
                    a.incident.push([0; 8]);
                    a.coordinates.len() - 1
                });
                assert_eq!(a.incident[id][j], 0, "duplicate cell");
                a.incident[id][j] = i as u32 + 1;
                *out = u32::try_from(id).unwrap();
            }
            a.nodes.push(row);
            a.weights.push(w);
        }
        a
    }
    pub fn connectivity_bytes(&self) -> usize {
        32 * (self.nodes.len() + self.incident.len())
    }
}
impl Backend {
    pub fn compact(&self, a: &Active, u: &[f32], k: &[f32], runs: usize) -> (Vec<f32>, f64) {
        assert_eq!(u.len(), 3 * a.coordinates.len());
        assert_eq!(k.len(), 576);
        let d = &self.device;
        let module = d.create_shader_module(ShaderModuleDescriptor {
            label: None,
            source: ShaderSource::Wgsl(include_str!("compact.wgsl").into()),
        });
        let pipe = d.create_compute_pipeline(&ComputePipelineDescriptor {
            label: None,
            layout: None,
            module: &module,
            entry_point: Some("main"),
            compilation_options: Default::default(),
            cache: None,
        });
        let init = |contents: &[u8]| {
            d.create_buffer_init(&util::BufferInitDescriptor {
                label: None,
                contents,
                usage: BufferUsages::STORAGE,
            })
        };
        let bufs = [
            init(bytemuck::cast_slice(u)),
            init(bytemuck::cast_slice(&a.weights)),
            init(bytemuck::cast_slice(k)),
            d.create_buffer(&BufferDescriptor {
                label: None,
                size: std::mem::size_of_val(u) as u64,
                usage: BufferUsages::STORAGE | BufferUsages::COPY_SRC,
                mapped_at_creation: false,
            }),
            init(bytemuck::cast_slice(&a.nodes)),
            init(bytemuck::cast_slice(&a.incident)),
        ];
        self.product(&pipe, &bufs, u.len(), runs)
    }
}
