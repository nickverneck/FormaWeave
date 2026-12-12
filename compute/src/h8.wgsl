// SPDX-License-Identifier: MIT OR Apache-2.0
@group(0) @binding(0) var<storage, read> u: array<f32>;
@group(0) @binding(1) var<storage, read> e: array<f32>;
@group(0) @binding(2) var<storage, read> k: array<f32>;
@group(0) @binding(3) var<storage, read_write> y: array<f32>;
@group(0) @binding(4) var<uniform> n: vec4<u32>;
fn offset(l:u32)->vec3<u32>{return vec3(l&1u,(l>>1u)&1u,l>>2u);}
@compute @workgroup_size(128)
fn main(@builtin(global_invocation_id) id:vec3<u32>){
 let a=id.x;
 let s=n.xyz+vec3(1u);
 if a>=s.x*s.y*s.z{return;}
 let p=vec3(a%s.x,a/s.x%s.y,a/(s.x*s.y));
 var acc=vec3(0.0);
 for(var l=0u;l<8u;l++){
  let cell=p-offset(l);
  if any(cell>=n.xyz){continue;}
  let scale=e[cell.x+n.x*(cell.y+n.y*cell.z)];
  if scale==0.0{continue;}
  var local=vec3(0.0);
  for(var j=0u;j<8u;j++){
   let q=cell+offset(j);
   let base=3u*(q.x+s.x*(q.y+s.y*q.z));
   for(var d=0u;d<3u;d++){
    let i=(3u*j+d)*24u+3u*l;
    local+=vec3(k[i],k[i+1u],k[i+2u])*u[base+d];
   }
  }
  acc+=scale*local;
 }
 y[3u*a]=acc.x;y[3u*a+1u]=acc.y;y[3u*a+2u]=acc.z;
}
