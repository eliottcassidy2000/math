'use strict';
console.log((()=>{
const expect=(p,b)=>Array.from({length:b-1},(_,i)=>Array((p-1)/2).fill(i+1)).flat().concat(b);
function test(p,b){
 const half=(p-1)/2,t=[0,...Array.from({length:half},(_,i)=>i+1)],marks=[[-1,0],[0,1]];
 for(let j=1;j<=b;j++)for(const x of t)marks.push([j,x]);
 const P=BigInt(p),sets=[...Array(b+1)].map((_,i)=>P**BigInt(i)),mod=P**20n;
 const normalize=z=>(z%mod+mod)%mod;
 const ord=z=>{if(z===0n)return 20;let k=0;while(z%P===0n){z/=P;k++}return k};
 const ram=(i,z)=>z%sets[i]===0n?(P-1n)*sets[i-1]:z%sets[i-1]===0n?-sets[i-1]:0n;
 const chars=[()=>1n,(j,x)=>ram(1,BigInt(x))];
 for(let i=1;i<=b;i++)for(const r of t)chars.push((j,x)=>{
  if(j===-1)return (r?2n:1n)*ram(i,0n);
  const base=j===0?0n:sets[b-j],shift=BigInt(r*x)*sets[i-1];
  return r?ram(i,base+shift)+ram(i,base-shift):ram(i,base);
 });
 const idx=new Map(marks.map((x,i)=>[x.join(),i]));
 const A=chars.map(f=>{
  const v=marks.map(([j,x])=>f(j,x));
  return marks.map(([j,x],c)=>{
   if(j===-1)return v[c];
   const parent=j<=1?0:idx.get([j-1,0].join());
   const w=j>=1&&x===0?sets[b-j+1]:P;
   if((v[c]-v[parent])%w)throw Error("weight");
   return normalize((v[c]-v[parent])/w)
  })
 });
 function inv(x){let a=x,b=mod,u=1n,v=0n;while(b){let d=a/b;[a,b]=[b,a%b];[u,v]=[v,u-d*v]}return normalize(u)}
 const out=[],N=A.length;
 for(let i=0;i<N;i++){
  let x=i,y=i,w=ord(A[i][i]);
  for(let j=i;j<N;j++)for(let l=i;l<N;l++){let z=ord(A[j][l]);if(z<w){x=j;y=l;w=z}}
  if(w===20)throw Error("precision");
  [A[x],A[i]]=[A[i],A[x]];for(let j=0;j<N;j++)[A[j][i],A[j][y]]=[A[j][y],A[j][i]];
  const d=P**BigInt(w),u=inv(A[i][i]/d);
  for(let l=i;l<N;l++)A[i][l]=normalize(A[i][l]*u);
  for(let j=i+1;j<N;j++){let u=A[j][i]/d;for(let l=i;l<N;l++)A[j][l]=normalize(A[j][l]-u*A[i][l])}
  if(w)out.push(w)
 }
 if(out.join()!==expect(p,b).join())throw Error(JSON.stringify({p,b,out}));
 return {p,b,out};
}
return [3,5,7,11].flatMap(p=>[1,2,3,4,5].map(b=>test(p,b)));

})());
