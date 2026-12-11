import assert from 'node:assert/strict';
function make(a,b,d){
 const A=[...Array(a)].map((_,i)=>1+i);
 const B=[...Array(b)].map((_,i)=>1+a+i);
 const E=[];
 const add=(v,w,c=1)=>{if(c&&v!==w)E.push([v,w,c]);};
 const cycle=(w,t)=>{for(let j=0;j<w.length;j++)add(w[j],w[(j+1)%w.length],t);};
 if(d===1){for(const v of A.concat(B))add(0,v);return E;}
 const q=d>>1,r=d&1;
 if(a===b){
  if(a===1){add(0,1,q+r);add(0,2,q+r);add(1,2,q);return E;}
  const seq=[0,...A.flatMap((u,i)=>[u,B[i]])];
  cycle(seq,r?q-1:q);
  if(r){
   const L=[0,...A],R=[...B,0],s=a+1;
   // The edge L[1]--R[s-1] is in the matching, so identify its endpoints with the apex.
   const f=v=>v===1?0:v;
   // Rename the former apex L[0] as original left vertex 1.
   const l=(i)=>i===0?1:f(L[i]);
   for(let i=0;i<s;i++){add(l(i),R[i]);add(l((i+1)%s),R[i]);add(l((i+2)%s),R[i]);}
  }
 }else{
  const L=[0,...A],R=B.slice(0,a+1),s=a+1;
  for(let i=0;i<s;i++){add(L[i],R[i],q);add(L[(i+1)%s],R[i],q);}
  for(const v of B.slice(s))if(r&&a===1){add(0,v,q+1);add(A[0],v,q);}else add(0,v,d);
  if(r&&a>=2){for(let i=0;i<s;i++)add(L[(i+2)%s],R[i]);}
  if(r&&a===1){add(0,B[0]);add(0,B[1]);if(b===2)add(0,A[0]);}
 }
 return E;
}
function budget(a,b,d){return d===1?a+b:a===b?Math.ceil((a+b+1)*d/2):(a===1&&b===2&&d%2?1:0)+b*d;}
let tests=0,cuts=0;
for(let a=1;a<=6;a++)for(let b=a;b<=7;b++)for(let d=1;d<=12;d++){
 const E=make(a,b,d);let min=1e9;
 assert.equal(E.reduce((r,[,,c])=>r+c,0),budget(a,b,d));
 for(const [u,v] of E)assert.ok(u===0||v===0||(u<=a)!==(v<=a));
 for(let m=1;m<(1<<(a+b));m++){
  let w=0;for(const [u,v,n] of E){const x=u?(m>>(u-1))&1:0,y=v?(m>>(v-1))&1:0;if(x!==y)w+=n;}
  min=Math.min(min,w);cuts++;
 }
 if(min!==d)throw Error(JSON.stringify({a,b,d,min,E}));tests++;
}
console.log({tests,cuts});