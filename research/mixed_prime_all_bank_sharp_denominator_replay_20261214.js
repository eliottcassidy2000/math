const norm=(p,js)=>{let n=p.length, d=3**n, a=new Float64Array(d), pow=p.map((_,i)=>3**i), mk=p.map((_,i)=>1<<i);for(const [coeff,...shift] of js){let loc=shift.reduce((s,i)=>s+pow[i],0), w=coeff*shift.reduce((s,i)=>s*p[i],1);for(let k=0;k<1<<n;k++){let x=loc,v=w;for(let i=0;i<n;i++)if(k&mk[i]){x+=pow[i];v=-v;}a[x]+=v;}}let out=0;for(let x=0;x<d;x++){let max=0;for(let i=0;i<n;i++){let z=0,pos=Math.floor(x/pow[i])%3;for(let k=1;k<=pos;k++)z+=a[x-k*pow[i]];max=Math.max(max,Math.abs(z)+Math.abs(z+a[x]));}out+=max;}return out;};
const all=[[2,3],[2,3,5],[2,5,7],[3,5,7],[2,3,5,7],[3,5,7,11],[2,3,5,7,11],[2,3,5,7,11,13],[2,3,5,7,11,13,17],[2,3,5,7,11,13,17,19]];
let checked=0,examples=[];
for(const p of all){
 const n=p.length, limit=(1<<n)-1;let best=Infinity,W;
 for(let u=1;u<limit;u+=2){
  const I=[],J=[];
  for(let i=0;i<n;i++)((u>>i)&1?I:J).push(i);
  const U=I.reduce((a,i)=>a*p[i],1),V=J.reduce((a,i)=>a*p[i],1);
  const got=norm(p,[[-1],[(-1)**I.length,...I],[(-1)**J.length,...J]]);
  if(got!==(1<<n)*(1+U+V)-2)throw Error([p,I,J,got]);
  checked++;
  if(got<best){best=got;W=[U,V];}
 }
 examples.push([p,W,best/(1<<n)]);
}
console.log({checked,examples});
