# The full depth-118 four-mark bank can bring all four drivers down to one

The [two-layout minimax](./gilbreath-depth118-after-fold-exact-four-driver-minimax.md) kept the layouts that had been extremal before sign changes; one of those never gets below 15.39% of the old giant. Letting the whole four-mark bank compete gives a completely different answer. Running the same exact sign sweep on all binom(24,4)=10626 layouts gives:

| allowed scale | minimizing offsets | scale | minimum maximum |
|---|---|---:|---:|
| nonnegative real | 6,26,54,86 | 1495381495258030357016782942815387653/36 | 1/9 |
| nonnegative integer | 6,26,30,54 | 41538374868278621028243970633760768 | 1 |

The actual driver tuples in those two cases are respectively (1/9,1/9,1/18,1/36) and (1,0,0,0). In particular a huge retained giant can collapse even when all four marked outputs must shrink under the same scale. The first-fold optimizer was not an optimizer after the folds.

For the integer witness, the chronological appended half-gaps before scaling are (3,10,2,12), so their left-edge driver tape is (3,7,1,1). Propagating the marked old columns with exact absolute differences, rather than replacing them by parity, gives the four displayed values. The real optimum and integer lower bound are certified by the exhaustive rational sweep below: each interval of scale has affine gates, and the maximum of the four selected outputs is minimized at a chart endpoint or a crossing of driver lines. Checking neighboring integers recovers the discrete optimum.

This is still a synthetic scaling test. The original finite bank was sieved at the *unscaled* offsets; scaling them by an enormous integer does not preserve all of those sieves or exhibit consecutive primes. The result invalidates extrapolating a positive giant fraction across all scaled layouts, not a Gilbreath statement about prime inputs or the full leading-wall test.

```js
const G=[332306998946228968225951765070086145n,166153499473114484112975882535043073n,249230249209671726169463823802564609n,207691874341393105141219853168803841n];
const abs=x=>x<0n?-x:x;
function gcd(a,b){while(b){[a,b]=[b,a%b]}return abs(a)}
function r(n,d=1n){if(d<0n){n=-n;d=-d}const g=gcd(n,d);return [n/g,d/g]}
const cmp=(a,b)=>a[0]*b[1]-b[0]*a[1];
const str=([n,d])=>n+'/'+d;
const evalL=([a,b],q)=>r(a*q[1]+b*q[0],q[1]);
function solve(o){
 const h=o.length;let x=o.map((v,i)=>BigInt(v-(o[i-1]||0))/2n),c=[];
 while(x.length){c.push(x[0]);x=x.slice(1).map((v,i)=>abs(v-x[i]));}
 let q=r(0n),best=null,ibest=null,pieces=0;
 for(;;){
  let next=null, a=G.map(g=>[g,0n]), out=[];
  const gate=([a,b],[c,d])=>{
   const A=a-c,B=b-d,S=A*q[1]+B*q[0],sg= S<0n||(S===0n&&B<0n)?-1n:1n;
   if(B){const cut=r(-A,B);if(cmp(cut,q)>0n&&(next===null||cmp(cut,next)<0n))next=cut}
   return [sg*A,sg*B];
  }
  for(let t=0;t<h+3;t++){
   const z=Array(4).fill(null);
   if(t<h)z[0]=gate(a[0],[0n,c[t]]);
   for(let j=1;j<4;j++)if(a[j-1]&&a[j])z[j]=gate(a[j-1],a[j]);
   if(t>=h-1)out.push(z[t-h+1]);
   a=z;
  }
  pieces++;
  function hit(p,int){
   if(cmp(p,q)<0n||(next&&cmp(p,next)>0n))return;
   const w=out.map(a=>evalL(a,p)).reduce((u,v)=>cmp(u,v)>0n?u:v);
   const old=int?ibest:best;
   if(old===null||cmp(w,old[1])<0n){if(int)ibest=[p,w];else best=[p,w];}
  }
  function consider(p){if(cmp(p,q)<0n||(next&&cmp(p,next)>0n))return;
   hit(p,false);const n=p[0]/p[1];hit(r(n),true);hit(r(n+1n),true);
  }
  consider(q);if(next)consider(next);
  for(let i=0;i<4;i++)for(let j=0;j<i;j++)if(out[i][1]!==out[j][1])consider(r(out[j][0]-out[i][0],out[i][1]-out[j][1]));
  if(!next)break;q=next;
 }
 return {c,pieces,best,ibest};
}
const P=[[2,1],[3,2],[5,3],[7,2],[11,4],[13,12],[17,4],[19,10],[23,10],[29,22],[31,22]];
const sites=Array.from({length:144},(_,i)=>i+1).filter(j=>P.every(([p,m])=>(Number(2n*G[0]%BigInt(p))+j)%p!==m));
function global(h){let best=null,ibest=null,layout,ilayout,count=0;function go(o,i){
 if(o.length===h){count++;const q=solve(o);if(!best||cmp(q.best[1],best[1])<0n){best=q.best;layout=o;}if(!ibest||cmp(q.ibest[1],ibest[1])<0n){ibest=q.ibest;ilayout=o;}return;}
 for(;i<=sites.length-h+o.length;i++)go([...o,sites[i]],i+1);
}go([],0);return {count,layout,ilayout,best:best.map(str),ibest:ibest.map(str)};}
const result=global(4);
if(JSON.stringify(result)!=="{\"count\":10626,\"layout\":[6,26,54,86],\"ilayout\":[6,26,30,54],\"best\":[\"1495381495258030357016782942815387653/36\",\"1/9\"],\"ibest\":[\"41538374868278621028243970633760768/1\",\"1/1\"]}")throw Error(JSON.stringify(result));
```
