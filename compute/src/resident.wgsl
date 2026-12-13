// SPDX-License-Identifier: MIT OR Apache-2.0
struct Dof {u:f32,r:f32,p:f32,ap:f32,inv:f32,f:f32}
struct Control {rz:f32,alpha:f32,beta:f32,res:f32,it:f32,scale:f32}
struct Cell {rho:f32,w:f32,dc:f32,grad:f32}
@group(0) @binding(0) var<storage,read_write> v:array<Dof>;
@group(0) @binding(1) var<storage,read_write> e:array<Cell>;
@group(0) @binding(2) var<storage,read> k:array<f32>;
@group(0) @binding(3) var<storage,read_write> c:array<Control>;
@group(0) @binding(4) var<uniform> n:vec4u;
@group(0) @binding(5) var<storage,read_write> tiles:array<vec2f>;
override stage:u32=0u;
var<workgroup> tmp:array<vec2f,128>;
fn sum(x:vec2f,l:u32)->vec2f{
 tmp[l]=x;workgroupBarrier();
 for(var j=64u;j>0u;j/=2u){
  if l<j {tmp[l]+=tmp[l+j];}
  workgroupBarrier();
 }
 let answer=tmp[0];workgroupBarrier();return answer;
}
fn off(i:u32)->vec3u{return vec3u(i&1u,(i>>1u)&1u,i>>2u);}
fn flat(p:vec3u,s:vec3u)->u32{return p.x+s.x*(p.y+s.y*p.z);}
fn xyz(i:u32,s:vec3u)->vec3u{return vec3u(i%s.x,i/s.x%s.y,i/(s.x*s.y));}
fn proj(r:f32)->f32{return 0.5+0.5*tanh(2.*r-1.)/tanh(1.);}
fn change(i:u32,t:f32)->f32{
 let r=e[i].rho;
 return clamp(r*sqrt(max(e[i].grad,1e-18)/t),max(.1,r-.14),min(1.,r+.14));
}
@compute @workgroup_size(128)
fn main(@builtin(global_invocation_id) id:vec3u,@builtin(local_invocation_index) l:u32){
 let a=id.x;let b=id.y;let s=n.xyz+vec3u(1u);
 let ne=n.x*n.y*n.z;let nd=3u*s.x*s.y*s.z;let start=b*nd;
 if stage==0u {
  if a<ne {let r=proj(e[a].rho);e[a].w=.001+.999*r*r*r;}
 }else if stage==1u || stage==3u {
  if 3u*a>=nd{return;}
  let p=xyz(a,s);let first=start+3u*a;
  if p.x==0u{return;}
  var q=vec3f(0.);var diag=vec3f(0.);
  for(var h=0u;h<8u;h++){
   let cell=p-off(h);
   if any(cell>=n.xyz){continue;}
   let w=e[flat(cell,n.xyz)].w;
   // Evaluate a 3x3 block per neighbor with one address calculation.
   let base=start+3u*flat(cell,s);
   for(var node=0u;node<8u;node++){
    let t=base+3u*flat(off(node),s);
    let m=72u*node+3u*h;
    let x=w*vec3f(k[m],k[m+1u],k[m+2u]);
    let y=w*vec3f(k[m+24u],k[m+25u],k[m+26u]);
    let z=w*vec3f(k[m+48u],k[m+49u],k[m+50u]);
    if stage==3u {
     q+=x*v[t].p;q+=y*v[t+1u].p;q+=z*v[t+2u].p;
    }else{
     q+=x*v[t].u;q+=y*v[t+1u].u;q+=z*v[t+2u].u;
     if node==h{diag+=vec3f(x.x,y.y,z.z);}
    }
   }
  }
  for(var j=0u;j<3u;j++){
   let t=first+j;
   if stage==1u{v[t].inv=1./diag[j];v[t].r=v[t].f-q[j];}
   else{v[t].ap=q[j];}
  }
 }else if stage==12u || stage==13u {
  let count=min(4096u,(nd+127u)/128u);
  var partial=vec2f(0.);var err=vec2f(0.);
  for(var j=a;j<nd;j+=128u*count){
   let d=v[start+j];
   let term=select(vec2f(d.r*d.r*d.inv,d.r*d.r),vec2f(d.p*d.ap,d.f*d.f),stage==13u)-err;
   let next=partial+term;err=(next-partial)-term;partial=next;
  }
  let pair=sum(partial,l);
  if l==0u{tiles[b*count+a/128u]=pair;}
 }else if stage==2u || stage==4u || stage==6u{
  let count=min(4096u,(nd+127u)/128u);
  var partial=vec2f(0.);var err=vec2f(0.);
  for(var j=l;j<count;j+=128u){
   let term=tiles[b*count+j]-err;
   let next=partial+term;err=(next-partial)-term;partial=next;
  }
  let dots=sum(partial,l);
  if l==0u{
   if stage==4u{
    c[b].alpha=select(0.,c[b].rz/dots.x,dots.x>1e-29 && c[b].res>1e-10*dots.y);
    if c[b].alpha!=0.{c[b].it+=1.;}
   }else{
    c[b].beta=select(0.,dots.x/max(c[b].rz,1e-30),stage==6u && c[b].alpha!=0.);
    c[b].rz=dots.x;c[b].res=dots.y;
    if stage==2u{c[b].it=0.;}
   }
  }
 }else if stage==5u || stage==7u{
  for(var j=0u;j<3u;j++){
   let t=3u*a+j+start;if t>=start+nd{return;}
   if stage==5u{
    v[t].u+=c[b].alpha*v[t].p;
    v[t].r-=c[b].alpha*v[t].ap;
   }else{v[t].p=v[t].inv*v[t].r+c[b].beta*v[t].p;}
  }
 }else if stage==8u{
  if a>=ne{return;}
  let p=xyz(a,n.xyz);var energy=0.;
  for(var h=0u;h<n.w;h++){
   var x:array<f32,24>;
   for(var j=0u;j<24u;j++){x[j]=v[h*nd+3u*flat(p+off(j/3u),s)+j%3u].u;}
   for(var j=0u;j<24u;j++){for(var i=0u;i<24u;i++){energy+=x[j]*k[j*24u+i]*x[i];}}
  }
  let r=e[a].rho;
  e[a].dc=energy*2.997*pow(proj(r),2.)*(1.-pow(abs(tanh(2.*r-1.)),2.))/tanh(1.);
 }else if stage==9u{
  if a>=ne{return;}
  let p=xyz(a,n.xyz);var total=0.;var den=0.;
  for(var j=0u;j<27u;j++){
   let t=xyz(j,vec3u(3u))-vec3u(1u);let q=p+t;
   if any(q>=n.xyz){continue;}
   let w=max(0.,1.5-length(vec3f(vec3i(t))));let i=flat(q,n.xyz);
   total+=w*e[i].dc*e[i].rho;den+=w;
  }
  e[a].grad=total/(den*e[a].rho);
 }else if stage==10u{
  var lo=-35.;var hi=35.;
  for(var j=0u;j<26u;j++){
   let m=(lo+hi)*.5;var vol=0.;
   for(var i=l;i<ne;i+=128u){vol+=proj(change(i,exp(m)));}
   if sum(vec2f(vol,0.),l).x>f32(ne)*.5{lo=m;}else{hi=m;}
  }
  if l==0u{c[0].scale=exp(hi);}
 }else if stage==11u && a<ne{e[a].rho=change(a,c[0].scale);}
}
