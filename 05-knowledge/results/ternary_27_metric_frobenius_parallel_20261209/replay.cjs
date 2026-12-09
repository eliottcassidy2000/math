"use strict";
const eq=(a,b,m)=>{if(JSON.stringify(a)!==JSON.stringify(b))throw Error(m+": "+JSON.stringify([a,b]));};
const ck=(x,m)=>{if(!x)throw Error(m);};
const R=n=>Array.from({length:n},(_,i)=>i),F=[0,1,2],P=F.flatMap(a=>F.flatMap(b=>F.map(c=>[a,b,c])));
// Numerator coordinates at common denominator 130: real a+b*sqrt(3), imaginary c+d*sqrt(3).
const v=[[0,0,0,0,1],[1,0,0,0,1],[1,0,0,1,2]];
const u=[[1,0,1],[3,4,5],[5,12,13]];
const pts=P.map(p=>p.reduce((out,q,i)=>{
 const [a,b,c,d,h]=v[q], [r,s,t]=u[i], k=130/(h*t);
 return out.map((x,j)=>x+k*[r*a-s*c,r*b-s*d,s*a+r*c,s*b+r*d][j]);
},[0,0,0,0]));
eq(new Set(pts.map(x=>x.join(","))).size,27,"exact injectivity");
const ham=(a,b)=>a.reduce((s,x,i)=>s+(x!==b[i]),0);
let e=0;
for(let i=0;i<27;i++)for(let j=i+1;j<27;j++){
 const [a,b,c,d]=pts[i].map((x,k)=>x-pts[j][k]);
 const unit=a*a+c*c+3*(b*b+d*d)===130**2 && a*b+c*d===0;
 eq(unit,ham(P[i],P[j])===1,"induced metric Hamming graph");
 if(unit)e++;
}
eq(e,81,"81 unit edges");
const mod=x=>(x%3+3)%3,L=([a,b,c])=>[0,a,b],S=([a,b,c])=>[a,mod(a+b),mod(b+c)], key=x=>x.join("");
const power=(f,x,k)=>{for(let i=0;i<k;i++)x=f(x);return x;};
let dirs=new Set(),one=new Set();
for(const x of [[1,0,0],[0,1,0],[0,0,1]])for(let j=0;j<3;j++){
 const y=power(S,x,j);dirs.add(key(y));dirs.add(key(y.map(a=>mod(-a))));
 if(j<2){one.add(key(y));one.add(key(y.map(a=>mod(-a))));}
}
eq([dirs.size,one.size],[14,10],"7 and 5 projective directions");
for(let i=0;i<27;i++)for(let j=i+1;j<27;j++){
 const a=P[i],b=P[j], d=key(a.map((h,k)=>mod(h-b[k])));
 if(a[0]===b[0])eq(dirs.has(d),true,"full K9 inside first digit fiber");
 if(dirs.has(d))ck(a[1]!==b[1]||mod(a[2]+a[0])!==mod(b[2]+b[0]),"saturated 9-coloring");
 if(one.has(d))ck(mod(a.reduce((x,y)=>x+y,0))!==mod(b.reduce((x,y)=>x+y,0)),"two phase 3-coloring");
}
for(const p of P)eq(power(S,p,3),p,"Frobenius order three");
function base3(n){return [n%3,Math.floor(n/3)%3,Math.floor(n/9)%3];}
for(const n of R(27)){
 const z=(n-13+27)%27;
 eq(L(base3(z)),base3((3*n+1-13+27)%27),"unhalved Collatz affine digit shift");
}
console.log("PASS: induced 27-point metric chart, Collatz digit shift, and exact Frobenius saturation chromatic jump 3 to 9.");

const lines=R(3).flatMap(j=>P.filter(p=>p[j]===0).map(p=>[j,p]));
const incidence=Array.from({length:54},()=>[]);
for(let j=0;j<27;j++)for(let n=0;n<27;n++){
 const [d,v]=lines[j];
 if(P[n].every((a,k)=>k===d||a===v[k])){incidence[n].push(27+j);incidence[27+j].push(n);}
}
function layers(s){
 const d=Array(54).fill(-1),q=[s];d[s]=0;
 for(let k=0;k<q.length;k++)for(const y of incidence[q[k]])if(d[y]<0){d[y]=d[q[k]]+1;q.push(y);}
 return Array.from({length:1+Math.max(...d)},(_,i)=>d.filter(x=>x===i).length);
}
eq(layers(0),[1,3,6,12,12,12,8],"Gray graph point-root shells");
eq(layers(27),[1,3,6,12,16,12,4],"Gray graph line-root shells");
console.log("PASS: Gray graph has different point and line perspectives.");
