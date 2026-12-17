// Run: node research/code/heraclitus_gilbreath_strict_apex_lucas_replay.js
const one=i=>1, S=d=>i=>Math.floor(i/d)%2?-1:1;
const mul=(a,b)=>i=>a(i)*b(i), neg=f=>i=>-f(i);
const expect=(x,msg)=>{if(!x) throw Error(msg)};
function minus(d){
  if(d===1)return [one];
  const a=minus(d/2), b=a.slice(), s=S(d/2);
  a[a.length-1]=mul(a.at(-1),s); b[b.length-1]=mul(b.at(-1),neg(s));
  return a.concat(b);
}
function appendPlus(t,d){
  const s=S(d),a=minus(d);
  t[t.length-1]=mul(t.at(-1),s); a[a.length-1]=mul(a.at(-1),neg(s));
  t.push(...a);
}
function signs(N){
  if(N===1)return [one];
  const bits=[];for(let d=1;d<=N;d*=2)if(N&d)bits.push(d);
  const t=[one,one], pair=bits.length===1?[N/2,N/2]:bits.slice(0,2);
  for(const d of pair)for(let e=1;e<d;e*=2)appendPlus(t,e);
  for(const d of bits.slice(2))t.push(...minus(d));
  return t;
}
function verify(N){
  const t=signs(N);expect(t.length===N&&t[0]===one,"schedule "+N);
  let row=Array.from({length:N+1},(_,i)=>Array.from({length:N+1},(_,j)=>i===j?1n:0n));
  for(const s of t)row=row.slice(1).map((z,i)=>z.map((v,j)=>BigInt(s(i))*(v-row[i][j])));
  const c=row[0], b=N.toString(2).split("1").length-1;
  const support=c.flatMap((v,i)=>v?[[i,Number(v)]]:[]);
  expect(support.length===(b===1&&N>1?3:2**b),"support "+N);
  for(let i=0;i<=N;i++)expect((c[i]&1n)===((i&N)===i?1n:0n),"Lucas "+N);
  let y=[1n];
  for(let j=t.length-1;j>=0;j--){
    const a=[0n];
    for(let i=0;i<y.length;i++)a.push(a.at(-1)+BigInt(t[j](i))*y[i]);
    const min=a.reduce((m,x)=>x<m?x:m,0n);
    y=a.map(x=>x-min+1n);
  }
  let d=y;
  for(const s of t){
    const v=d.slice(1).map((x,i)=>BigInt(s(i))*(x-d[i]));
    expect(v.every(x=>x>0n),"chamber "+N); d=v;
  }
  expect(d[0]===1n,"apex "+N);
  return support;
}
for(let n=2;n<=130;n++){
  const c=verify(n-1);
  if([3,5,6,10,17,42,64,65,128,129].includes(n))console.log(n,c.length>10?c.length:c);
}
console.log("All widths 2–130 verified in exact integers.");
