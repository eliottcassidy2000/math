// Extended Reed-Solomon affine cosets: sharp departure and two-offset formula.
function bin(n,k){if(k<0||k>n)return 0;let x=1;for(let i=1;i<=k;i++)x=x*(n-i+1)/i;return x;}
let cosets=0, distanceTwo=0, configs=0;
for(const q of [2,3,5,7])for(let k=2;k<=Math.min(4,q);k++)for(let m=k+1;m<=q+1;m++){
 const code=[];
 for(let j=0;j<q**k;j++){
  let o=j;const a=Array.from({length:k},()=>{let v=o%q;o=Math.floor(o/q);return v;});
  code.push(Array.from({length:m},(_,i)=>i===q?a[k-1]:a.reduceRight((s,v)=>(s*i+v)%q,0)));
 }
 for(let j=0;j<q**(m-k);j++){
  let v=j;const b=Array.from({length:m},(_,i)=>{if(i<k)return 0;const w=v%q;v=Math.floor(v/q);return w;});
  let S=0,max=-1,witness;
  for(const w of code){const h=w.reduce((s,x,i)=>s+(x===b[i]),0);if(h>max){max=h;witness=w;}S+=bin(h-1,k-1);}
  const gap=S-bin(m-1,k-1);
  if(j&&gap<bin(m-2,k-1))throw Error("sharp lower");
  if(j&&((gap===bin(m-2,k-1))!==(max===m-1)))throw Error("equality");
  if(!j&&gap)throw Error("concurrent baseline");
  if(max===m-2){
   const I=witness.map((x,i)=>x!==b[i]?i:-1).filter(i=>i>=0);
   const B=code.filter(w=>I.every(i=>w[i]===b[i])&&w.reduce((s,x,i)=>s+(!I.includes(i)&&x===b[i]),0)===k-1).length;
   if(gap!==bin(m-3,k-1)+bin(m-2,k-1)-B)throw Error("two offsets");
   if(B*(k-1)>bin(m-2,k-2))throw Error("packing");
   distanceTwo++;
  }
  cosets++;
 } configs++;
}
console.log({configs,cosets,distanceTwo});