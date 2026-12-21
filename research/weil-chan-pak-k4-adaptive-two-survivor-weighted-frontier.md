# Adaptive low-bit reports save four bits at the first whole-report erasure

Use the 193 physical probes of [Lagrange's weighted erasure bank](https://github.com/eliottcassidy2000/math/blob/023f6435ba35fa45cd0da89f26666ead6116cbb4/research/lagrange-chan-pak-k4-three-erasure-safe-reports-fifteen-low-bits.md) on the 64 labeled K4 cores. A width-s report returns the bottom s bits of (W−1)/2, for the strong host count W. An announced erasure spends the requested width but reveals no bits. No physical mask may be reused. We minimize maximum charged bits using *at most e+2 attempts*, the smallest possible worst-case attempt budget because one count never identifies all cores.

For e=0 through 7 the exact adaptive charges are **7+4e**:

| Erased reports allowed | Max attempts | Adaptive bits | Known sharp fixed bits |
|---:|---:|---:|---:|
| 0 | 2 | 7 | 9 |
| 1 | 3 | 11 | 15 |
| 2 | 4 | 15 | 21 |
| 3 | 5 | 19 | 28 |
| 4 | 6 | 23 | 35 |
| 5 | 7 | 27 | 42 |
| 6 | 8 | 31 | 50 |
| 7 | 9 | 35 | 62 |

The fixed multi-erasure column is [Hardy's full two-survivor frontier](https://github.com/eliottcassidy2000/math/blob/ed21fb75642c3ab2238446ad7f1f0e71800fa84f/research/hardy-chan-pak-k4-two-survivor-report-frontier.md), not a new fixed-bank claim. The exact two-report fixed cost 9 is independently checked in the replay below.

## Why the adaptive search is exact

Until the first successful report, the original universe of 64 cores is still possible. Keep the set X of already erased physical masks. Try any fresh mask and width. If it is erased, recurse on the unchanged universe with one fewer erasure and the reduced bit budget. If it succeeds, each returned value defines a fibre. With r remaining erasures and r+1 remaining attempts, the strategy must be able to decode from exactly one future success. On the branch where reports are erased until the last attempt, each offered mask must distinguish the fibre by itself (that attempt might instead succeed, followed by erasures). The optimum for a nonsingleton fibre is therefore the sum of its r+1 cheapest *distinct* individually injective masks, excluding X and the current mask. A singleton needs no reports.

For a mask and fibre the least injective width is one plus the maximum 2-adic valuation of a nonzero XOR of two returned counts, or infinity if two exact counts agree. For the recurrence through E erasures it suffices to keep the E+1 least-cost candidate masks per fibre, after excluding its opening mask: r+1 are needed now and at most E−r may have been erased earlier. Considering both branches at every state is necessary and sufficient and never rereads a physical mask. Erasing the first report also gives the valid start bound of one more bit than the optimum with one fewer erasure.

An optimal first query is mask 3208 at width four for every listed e. Its successful fibres have at most seven cores on the initial successful branch. At one erasure, success of the first query uses at most ten bits, while erasing it spends four and leaves an optimal seven-bit two-report strategy with opening mask 3152 at width four. These are constraints on physically available counts and on charged widths, not Tate rank error or prescribed path-count realization.

```js
function tabulate(){
 const keys=new Set(),K=[0,1,2,3],edges=[];
 for(const i of K)for(const j of K)if(i<j)edges.push([i,j]);
 for(const i of K)for(const j of K)if(i!==j){
  const path=[j,...K.filter(k=>k!==i&&k!==j)],q=[];
  for(let k=0;k<3;k++){q.push(3*path[k]+k);if(k+1<path.length)q.push(3*path[k+1]+k);}
  for(let z=0;z<(1<<q.length);z++)keys.add(q.reduce((s,k,i)=>s+((z>>i&1)<<k),0));
 }
 const masks=[...keys],tab=masks.map(q=>Array.from({length:64},(_,w)=>{
  const a=new Int32Array(9),D=new Int32Array(512*9),arc=(i,j)=>a[i]|=1<<j;
  edges.forEach(([i,j],k)=>w>>k&1?arc(i,j):arc(j,i));
  for(let i=4;i<7;i++)for(let j=i+1;j<7;j++)arc(i,j);
  for(const i of K)for(let j=4;j<7;j++)q>>(3*i+j-4)&1?arc(i,j):arc(j,i);
  for(let i=0;i<7;i++){arc(7,i);arc(i,8);}arc(8,7);
  for(let i=0;i<9;i++)D[(1<<i)*9+i]=1;
  for(let s=1;s<512;s++)for(let i=0;i<9;i++)if(D[s*9+i]){
   let z=a[i]&~s;while(z){const b=z&-z;z^=b;D[(s|b)*9+31-Math.clz32(b)]+=D[s*9+i];}
  }
  const W=D.slice(511*9).reduce((s,x)=>s+x,0);if(!(W&1))throw Error("parity");
  return (W-1)>>1;
 }));
 return {masks,tab};
}

function wider(D,E){
 const {masks,tab}=D,N=masks.length,V=[];
 function precision(row,F){
  let worst=0;
  for(let i=0;i<F.length;i++)for(let j=i+1;j<F.length;j++){
   const a=row[F[i]]^row[F[j]];if(!a)return Infinity;worst=Math.max(worst,32-Math.clz32(a&-a));
  }return worst;
 }
 for(let i=0;i<N;i++)for(let s=1;s<=10;s++){
  const B=new Map();tab[i].forEach((v,i)=>{const r=v&((1<<s)-1);if(!B.has(r))B.set(r,[]);B.get(r).push(i);});
  const groups=Array.from(B,([r,F])=>{let best=[];
   if(F.length>1){for(let j=0;j<N;j++)if(j!==i){const t=precision(tab[j],F);if(t<Infinity)best.push([j,t]);}best.sort((a,b)=>a[1]-b[1]||a[0]-b[0]);}
   return {r,F,best:best.slice(0,E+1)};
  });
  V.push({i,s,groups});
 }

 const answers=[], known=[];
 function check(e,B){
  const memo=new Map();let visits=0;
  function go(X,r,b){
   const id=r+":"+b+":"+X.join(",");if(memo.has(id))return memo.get(id);
   visits++;let win=null;
   for(const v of V){
    if(v.s>b-(r?known[r-1]:1))continue;
    if(X.includes(v.i))continue;let ok=true;
    for(const g of v.groups)if(g.F.length>1){
     let p=0,n=0;
     for(const [j,t] of g.best)if(!X.includes(j)){p+=t;n++;if(n===r+1)break;}
     if(n<r+1||p>b-v.s){ok=false;break;}
    }
    if(!ok)continue;
    if(r&&!go([...X,v.i].sort((a,b)=>a-b),r-1,b-v.s))continue;
    win=[masks[v.i],v.s];break;
   }
   memo.set(id,win);return win;
  }
  return [go([],e,B),visits];
 }
 for(let e=0;e<=E;e++){
   let s=e?known[e-1]+1:6;
   while(true){const [win,visits]=check(e,s);if(win){known[e]=s;answers.push({e,s,win,visits});break;}s++;if(s>60)throw Error("budget");}
 }
 return answers;
}

function solve(D,R){
const {masks,tab}=D,N=masks.length,V=[];
for(let s=1;s<=10;s++)for(let i=0;i<N;i++){
 const a=tab[i].map(x=>x&((1<<s)-1)),B=new Map();a.forEach((v,i)=>{if(!B.has(v))B.set(v,[]);B.get(v).push(i)});
 const pairs=Array.from(B.values()).flatMap(t=>t.flatMap((v,i)=>t.slice(i+1).map(w=>[v,w])));
 V.push({i,s,a,pairs});
}
const adj=V.map(()=>new Uint8Array(V.length)), F=Array.from({length:11},()=>Array(11).fill(0));
for(let i=0;i<V.length;i++)for(let j=i+1;j<V.length;j++){const a=V[i],b=V[j];if(a.i!==b.i&&a.pairs.every(([p,q])=>b.a[p]!==b.a[q])){adj[i][j]=1;F[a.s][b.s]++;}}
function one(r){
 let best=10*r+1,W=[],count=0,vis=0;
 function go(A,C,s){
  vis++;let n=r-A.length;if(!n){if(s<best){best=s;W=[];count=0;}if(s===best){count++;if(W.length<4)W.push(A.map(j=>[masks[V[j].i],V[j].s]));}return;}
  if(C.length<n||s+C.slice(0,n).reduce((u,j)=>u+V[j].s,0)>best)return;
  for(let k=0;k+n<=C.length;k++){
   const j=C[k],t=s+V[j].s;if(t+(n-1)*V[j].s>best)break;
   go([...A,j],C.slice(k+1).filter(v=>adj[j][v]),t);
  }
 }
 go([],V.map((v,i)=>i),0);
 return {r,best,W,count,vis};
}
return {rows:R.map(one),F};
}

const D=tabulate();if(D.tab.length!==193||Math.max(...D.tab.flat())!==997)throw Error("bank");
const a=wider(D,7);
if(a.some((z,i)=>z.s!==7+4*i||z.win[0]!==3208||z.win[1]!==4))throw Error("adaptive budgets");
if(solve(D,[2]).rows[0].best!==9)throw Error("fixed two-report cost");
```
