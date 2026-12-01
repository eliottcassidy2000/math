
const ok=b=>{if(!b)throw Error("check failed");};
const eq=(a,b)=>ok(JSON.stringify(a)===JSON.stringify(b));
const primes=[11,13,17,19,23,29,31];
const vals=primes.map(p=>[7*p*p+7*p+5,p*p-7*p-7]);
eq(vals,[[929,37],[1279,71],[2147,163],[2665,221],[3869,361],[6095,631],[6949,737]]);
ok(vals.every(([a,b])=>a%b!==0));
const N=525000,S=new Int32Array(N+1),tau=new Uint16Array(N+1);
for(let d=1;d<=N;d++)for(let m=d;m<=N;m+=d){S[m]+=d;tau[m]++;}
const hits=[];for(let n=1;n<=N;n++)if(tau[n]<=20&&S[n]===2*n+2)hits.push([n,tau[n]]);
eq(hits,[[20,6],[104,8],[464,10],[650,12],[1952,12],[130304,18],[522752,20]]);
const isPrime=n=>{for(let k=2;k*k<=n;k++)if(n%k===0)return false;return n>1;};
ok([1951,509,1021].every(isPrime));
const v=[];for(let i=1;i<=5;i++)for(let j=i+1;j<=5;j++)v.push([i,j]);
const e=[];for(let i=0;i<10;i++)for(let j=i+1;j<10;j++)if(!v[i].some(x=>v[j].includes(x)))e.push([i,j]);
const I=(x)=>x.map(z=>z===1?2:z===2?1:z).sort((a,b)=>a-b);
const fix=v.map((x,i)=>JSON.stringify(x)===JSON.stringify(I(x))?i:-1).filter(i=>i>=0);
const ec=e.filter(([i,j])=>fix.includes(i)&&fix.includes(j));
const single=fix.map(i=>ec.filter(p=>p.includes(i)).length);
eq(single.sort((a,b)=>a-b),[1,1,1,3]);
for(const i of fix)ok(ec.some(edge=>edge.includes(i)));

const poly=[
 [5,[1,-7,-7,-5]],[13,[1,-15,-15,-13]],
 [5,[1,-7,-7,-7,-7,-5]],[29,[1,-31,-31,-29]],[13,[1,-15,-15,-15,-13]]
];
for(const [p,c] of poly)ok(c.reduce((v,b)=>v*p+b,0)!==0);
eq([315,945,2835,3675,2205,1575].map(n=>S[n]-2*n),[-6,30,138,-282,36,74]);
eq(Array.from({length:9},(_,i)=>i+1).filter(i=>isPrime(2**(i+1)-3)),[2,3,4,5,8,9]);
const j2=x=>x.map(z=>z===1?2:z===2?1:z===3?4:z===4?3:z).sort((a,b)=>a-b);
const fix2=v.map((x,i)=>JSON.stringify(x)===JSON.stringify(j2(x))?i:-1).filter(i=>i>=0);
ok(fix2.length===2&&e.some(([i,j])=>fix2.includes(i)&&fix2.includes(j)));
let families=[];
for(let mask=0;mask<1<<10;mask++){
 const set=Array.from({length:10},(_,i)=>i).filter(i=>mask>>i&1);
 if(set.length===4&&!e.some(([i,j])=>set.includes(i)&&set.includes(j)))families.push(set);
}
ok(families.length===5&&families.every(c=>[1,2,3,4,5].some(t=>c.every(i=>v[i].includes(t)))));

console.log('Verified the fixed-point census, prime root tests and Petersen fixed-component certificates.');
