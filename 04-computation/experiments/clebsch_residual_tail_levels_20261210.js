// Finite local state counts for the first two Clebsch residual tail levels.
const gcd=(a,b)=>b?gcd(b,a%b):a;
function conv(a,b){
  const out=Array(a.length+b.length-1).fill(0n);
  a.forEach((x,j)=>b.forEach((y,k)=>out[j+k]+=x*y));return out;
}
function pow(a,k){let out=[1n];for(let i=0;i<k;i++)out=conv(out,a);return out;}
function counts(n,k){
  const w=Array.from({length:1+(n>>1)},(_,i)=>2*i===n?1n:2n), out=Array(k*(n>>1)+1).fill(0n);
  for(let m=0;m<w.length;m++){
    const a=w.slice(m),b=[0n,...a.slice(1)],A=pow(a,k),B=pow(b,k);
    A.forEach((x,j)=>out[j]+=x-B[j]);
  }
  return out;
}
const all=[];
for(let k=2;k<=12;k++){
  const groups=new Map;
  for(let n=2;n<=20;n++)counts(n,k).forEach((m,e)=>{
    if(e===0||m===0n)return;
    const a=n-1,b=e,d=gcd(a,b), key=[a/d,b/d].join("/");
    if(!groups.has(key))groups.set(key,[]);
    groups.get(key).push([n,e,Number(m)]);
  });
  const levels=[...groups].sort(([a],[b])=>{
    const [u,v]=a.split("/").map(Number),[x,y]=b.split("/").map(Number);
    return u*y-x*v;
  });
  const expected=k===2?[[4,2,4]]:k===3?[[4,4,6]]:k===4?[[2,2,24],[4,6,8]]:[[2,k-2,2*k*(k-1)]];
  if(JSON.stringify(levels[1][1])!==JSON.stringify(expected))throw Error(JSON.stringify({k,first:levels.slice(0,2)}));
  all.push({k,first:levels[0],second:levels[1]});
}
console.log(JSON.stringify(all));
