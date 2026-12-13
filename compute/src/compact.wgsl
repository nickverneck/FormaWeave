// SPDX-License-Identifier: MIT OR Apache-2.0
@group(0) @binding(0) var<storage,read> u:array<f32>;
@group(0) @binding(1) var<storage,read> w:array<f32>;
@group(0) @binding(2) var<storage,read> k:array<f32>;
@group(0) @binding(3) var<storage,read_write> y:array<f32>;
@group(0) @binding(4) var<storage,read> nodes:array<u32>;
@group(0) @binding(5) var<storage,read> incident:array<u32>;
@compute @workgroup_size(128)
fn main(@builtin(global_invocation_id) id:vec3u) {
 let a=id.x;
 if 3u*a>=arrayLength(&y){return;}
 var sum=vec3f(0.);
 for(var i=0u;i<8u;i++){
  let enc=incident[8u*a+i];if enc==0u{continue;}
  let c=enc-1u;var local=vec3f(0.);
  for(var j=0u;j<24u;j++){
   let base=3u*nodes[8u*c+j/3u]+j%3u;
   let m=j*24u+3u*i;
   local+=vec3f(k[m],k[m+1u],k[m+2u])*u[base];
  }
  sum+=w[c]*local;
 }
 y[a*3u]=sum.x;y[a*3u+1u]=sum.y;y[a*3u+2u]=sum.z;
}
