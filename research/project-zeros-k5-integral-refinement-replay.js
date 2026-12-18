// node project-zeros-k5-integral-refinement-replay.js
const E = [];
for (let i=0;i<5;i++) for(let j=i+1;j<5;j++) E.push([i,j]);
const zero=Array(10).fill(0);
const xs=[zero,[0,0,0,0,4,2,2,2,2,4],[2,2,2,2,4,4,4,4,4,4],[2,4,4,6,4,4,6,6,6,6],[6,6,6,6,7,7,6,6,7,7]];
const as=[zero,[0,0,0,0,2,1,1,1,1,2],[1,1,1,1,2,2,2,2,2,2],[1,2,2,3,2,2,3,3,3,3],[3,3,3,3,3,4,3,3,4,3]];
const minus=(x,y)=>x.map((v,i)=>v-y[i]);
const plus=(x,y)=>x.map((v,i)=>v+y[i]);
for(let m=1;m<=500;m++) for(const symmetric of [false,true]){
  const q=Math.floor(m/5), r=m%5;
  const x=symmetric&&r===4?plus(xs[1],xs[3]):xs[r];
  const a=symmetric&&r===4?plus(as[1],as[3]):as[r];
  const b=minus(x,a);
  const n=Array(32).fill(0);
  E.forEach(([i,j],k)=>{
    const z=(1<<i)|(1<<j);
    n[z]+=a[k]+4*q;
    n[z^31]+=b[k]+4*q;
  });
  const count=f=>n.reduce((s,v,i)=>s+(f(i)?v:0),0);
  if(count(()=>true)!==16*m || [0,1,2,3,4].some(i=>count(z=>z>>i&1)!==8*m))throw Error("marginal "+m);
  const worst=Math.max(...E.map(([i,j])=>Math.abs(count(z=>((z>>i)^(z>>j))&1)-10*m)));
  if(worst!==2*(Math.ceil(m/5)+(symmetric&&r===4?1:0)))throw Error("repair "+m);
  if(n.reduce((s,v,i)=>s+Math.abs(v-n[i^31]),0)/2!==(!symmetric&&r===4?4:0))throw Error("complements "+m);
}
console.log("Checked both repair budgets and complement counts at 500 refinements.");
