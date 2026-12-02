'use strict';
const check=(x,m)=>{if(!x)throw Error(m);};
const equal=(a,b)=>a.length===b.length&&a.every((v,i)=>v===b[i]);
const arr=(n,m)=>Array.from({length:n},(_,i)=>(m>>i)&1);
const reverse=a=>a.map((_,i)=>a[(a.length-i)%a.length]);
const comp=a=>a.map(x=>1-x);
const sum=a=>a.reduce((x,y)=>x+y,0);
function conv(a,b){return a.map((_,d)=>a.reduce((v,x,j)=>v+x*b[(d-j+a.length)%a.length],0));}
function layered(layers){
 const n=layers[0].length,g=layers.length;
 return Array.from({length:g},(_,d)=>{
  const parts=layers.map((a,i)=>conv(a,layers[(d-i+g)%g]));
  return Array.from({length:n},(_,i)=>sum(parts.map(p=>p[i])));
 });
}
function allowed(p,a,b,c,d){
 if((equal(a,c)&&equal(b,d))||(equal(a,d)&&equal(b,c)))return true;
 return sum(a)+sum(b)===p&&((equal(comp(a),c)&&equal(comp(b),d))||(equal(comp(a),d)&&equal(comp(b),c)));
}
function choose(n,k){let v=1;for(let i=1;i<=k;i++)v=v*(n+1-i)/i;return v;}
for(const p of [3,5,7]){
 const seen=new Map(),pins=new Set();
 for(let i=0;i<1<<p;i++)for(let j=0;j<1<<p;j++){
  const a=arr(p,i),b=arr(p,j),out=layered([a,b]),key=out.flat().join();
  check(equal(out[1],conv(a,b).map(x=>2*x)),'mixed interleaved product');
  if(seen.has(key)){const [c,d]=seen.get(key);check(allowed(p,a,b,c,d),'exact ambiguity class');}
  else seen.set(key,[a,b]);
  if(a[0]&&!b[0]&&!a[1]&&!b[1]){check(!pins.has(key),'two pins make injective');pins.add(key);}
 }
 check(seen.size===4**p/2-choose(2*p,p)/4+3*2**(p-2),'Burnside count');
}
for(const n of [3,5,7,9,11]){
 const J=Array(n).fill(1),O=Array(n).fill(0),R=J.map((_,i)=>+(i>0&&i<=(n-1)/2));
 for(let i=0;i<64;i++){
  const a=arr(n,((i+17)*1319)%(1<<n)),b=arr(n,((i+23)*1237)%(1<<n));
  const L=[R,a,comp(reverse(b)),J,O,b,comp(reverse(a))];
  check(L[0][0]===0&&L.every((s,d)=>s.every((v,j)=>(d===0&&j===0)||v+L[(7-d)%7][(n-j)%n]===1)),'literal tournament');
  const out=layered(L)[6],term=conv(R,reverse(a));
  check(equal(out,conv(a,b).map((x,j)=>2*x+2*n-1-2*term[j])),'seven-layer extraction');
 }
}
for(const [n,C] of [[7,[0,1,3]],[13,[0,1,3,9]]]){
 const k=C.length,d=new Set(),s=new Set();
 for(let i=0;i<k;i++)for(let j=0;j<k;j++){
  if(i!==j)d.add((C[i]-C[j]+n)%n);
  if(i<=j)s.add((C[i]+C[j])%n);
 }
 check(d.size===n-1&&s.size===k*(k+1)/2,'perfect difference addresses');
}
console.log('Checked the two-word square fibres, both pins, the seven-layer tournament product, and the order 7 and 13 addresses.');
