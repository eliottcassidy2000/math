function verify(){
const n=5,E=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push([i,j]);
const pc=x=>{let s=0;while(x){x&=x-1;s++;}return s};
function conn(v,e){if(!v)return true;let z=v&-v,r;do{r=z;for(let i=0;i<E.length;i++)if(e>>i&1){let a=(1<<E[i][0])|(1<<E[i][1]);if((a&v)===a&&(a&z))z|=a}}while(r!==z);return z===v}

const lim=1<<E.length;let seed=459, d=()=>((seed=(Math.imul(seed,1664525)+1013904223)>>>0)>>>16)%3+1;
let count=0, feasible=0;
for(let j=0;j<400;j++){
  const a=Array.from({length:n},d),b=Array.from({length:n},d), ae=E.map(([u,v])=>Math.min(a[u],a[v])), cap=E.map(([u,v])=>Math.min(b[u],b[v],d()));
  const req=[];for(let x=1;x<=3;x++)for(let y=1;y<=3;y++)req.push([a.reduce((s,z,i)=>s|((z>=x&&b[i]>=y?1:0)<<i),0),E.reduce((s,_,i)=>s|((ae[i]>=x&&cap[i]>=y?1:0)<<i),0)]);
  const ok=e=>req.every(([s,r])=>conn(s,r&e));
  const order=E.map((_,i)=>i).sort((i,j)=>ae[j]-ae[i]||cap[j]-cap[i]);
  for(let bank=0;bank<lim;bank++){
    count++;if(!ok(bank))continue;feasible++;
    let T=0;for(const i of order)if((bank>>i&1)&&!connInForest(E[i][0],E[i][1],T))T|=1<<i;
    if(!ok(T)||pc(T)!==n-1)throw [bank,a,b,cap,T];
  }
}
function connInForest(u,v,bank){let z=1<<u,r;do{r=z;for(let i=0;i<E.length;i++)if(bank>>i&1){let a=(1<<E[i][0])|(1<<E[i][1]);if(a&z)z|=a}}while(z!==r);return z>>v&1;}
return {count,feasible};
}
const r=verify(); if (r.count!==409600 || r.feasible!==41832) throw r; console.log(r);
