const assert = require('node:assert/strict');
function search(w,T){
 let rows=Array.from({length:1<<w},(_,i)=>BigInt(i)),N=1<<w,mask=N-1;
 for(let t=1;t<=T;t++){
  rows=rows.map(x=>x^((x<<1n)|(x<<2n)));if(t%2===0)continue;
  const addr=[];rows.forEach((x,i)=>addr[Number(x&BigInt(mask))]=i);
  let dif=[];for(let a=0;a<N;a++)for(let d of [1<<(w-2),1<<(w-1)])if(a<(a^d))dif.push(rows[addr[a]]^rows[addr[a^d]]);
  if(t===7&&w===3&&rows[1]!==28479n)throw Error(rows[1]);
  const m=new Map(),step=Array.from({length:N},(_,i)=>1n<<BigInt(i));
  for(let j=w;j<w+2*t;j++){let f=0n;const v=1n<<BigInt(j);for(let i=0;i<N;i++)if(!(dif[i]&v))f|=step[i];if(!m.has(f))m.set(f,j);}
  let a=[...m.entries()];for(let i=0;i<a.length;i++)for(let j=i;j<a.length;j++)if(!(a[i][0]&a[j][0])){
   let u=a[i][0]|a[j][0];for(let k=j;k<a.length;k++)if(!(u&a[k][0]))return {w,t,sites:[a[i][1],a[j][1],a[k][1]],profiles:a.length};
  }
 }
 return {w,T,none:true};
}
assert.deepEqual(search(6,453),{w:6,t:453,sites:[94,524,663],profiles:888});
let rows=Array.from({length:64},(_,i)=>BigInt(i));
for(let t=0;t<453;t++)rows=rows.map(x=>x^((x<<1n)|(x<<2n)));
const bank=[0,0,0,0,1,1,1,1,2,2,2,2,3,3,3,3,4,4,5,5,94,524,663];
let tight=0;
for(let a=0;a<64;a++)for(let b=0;b<a;b++){
 const d=bank.reduce((s,j)=>s+Number((rows[a]^rows[b])>>BigInt(j)&1n),0);
 assert.ok(d>=4); if(d===4)tight++;
}
assert.equal(tight,107);console.log({pairs:2016,tight});
