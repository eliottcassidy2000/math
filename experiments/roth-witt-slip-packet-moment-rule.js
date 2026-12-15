const assert = require('node:assert/strict');
const mod=(a,m)=>((a%m)+m)%m;
const vp=(a,p)=>{if(!a)return Infinity;let n=0;while(a%p===0n){a/=p;n++}return n};
const sum=(xs,j)=>xs.reduce((c,x)=>c+x**BigInt(j),0n);
function best(p,r) {
  let record, tmax=0, examined=0;
  function walk(xs,lo){
    if(xs.length===r){
      examined++;
      let t=1;while(t<=r && mod(sum(xs,t),p)===0n)t++;
      assert(t<=r);
      if(t>tmax){tmax=t;record=xs}
      return;
    }
    for(let a=lo;a<p;a++)walk([...xs,a],a);
  }
  walk([],1n);return [tmax,record,examined];
}
function lift(p,xs,t,steps) {
  const ys=[...new Set(xs)];const m=ys.map(y=>BigInt(xs.filter(x=>x===y).length));
  const w=t-1;
  let q=p;
  const moment=j=>ys.reduce((z,y,h)=>z+m[h]*y**BigInt(j),0n);
  for(let s=1;s<steps;s++,q*=p){
    const rows=Array.from({length:w},(_,i)=>{
      const j=i+1;
      return [...ys.slice(0,w).map((y,h)=>mod(BigInt(j)*m[h]*y**BigInt(i),p)),mod(-moment(j)/q,p)]
    });
    for(let i=0;i<w;i++){
      const pos=rows.findIndex((row,j)=>j>=i && row[i]!==0n);
      assert(pos>=i);[rows[i],rows[pos]]=[rows[pos],rows[i]];
      let inv=1n;while(mod(inv*rows[i][i],p)!==1n)inv++;
      rows[i]=rows[i].map(a=>mod(a*inv,p));
      for(let j=0;j<w;j++)if(j!==i){
        const x=rows[j][i]; rows[j]=rows[j].map((a,h)=>mod(a-x*rows[i][h],p));
      }
    }
    for(let j=0;j<w;j++)ys[j]+=q*rows[j][w];
    for(let j=1;j<=w;j++)assert.equal(mod(moment(j),q*p),0n);
  }
  return ys.flatMap((y,h)=>Array(Number(m[h])).fill(y));
}
const primes=[3n,5n,7n,11n,13n,17n,19n,23n,29n,31n];
let checked=0,profiles=0;
for(const p of primes)for(let r=1;r<=4&&r<p;r++){
  const [t,xs,n]=best(p,r);checked+=n;
  assert.equal(t,r<=2?r:r===3?((p-1n)%3n===0n?3:2):((p-1n)%4n===0n?4:p===7n?2:3));
  const k=8;const us=lift(p,xs,t,k);
  for(let e=1;e<=4;e++){
    const es=Array(r+1).fill(0n);es[0]=1n;
    for(const u of us)for(let j=r;j>=1;j--)es[j]+=u*p**BigInt(e)*es[j-1];
    const charge=Math.max(0,...es.slice(1).map(c=>k-1-vp(c,p)));
    assert.equal(charge,Math.max(0,k-1-e*t));profiles++;
  }
}
console.log(JSON.stringify({checked,profiles}));
