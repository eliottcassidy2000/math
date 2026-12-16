# Two wraps already give exact raw Petersen class and scale budgets

On the first [30-wrap rooted affine placement](https://github.com/eliottcassidy2000/math/blob/f48e4aea600b655a4541dd66407319269e13e28b/research/petersen-one-triple-query-six-adaptive-class-reads.md), discard all Petersen incidence requirements and only allow products P<3M, where M is the minimum order. Before the third wrap, **all six pentagon splits are decidable with one incorrect cell**, even though a physical cell never flips two of these scales between their lower and upper histories. Moreover the hidden **scale** itself is recoverable. This does not distinguish the two orders within a scale.

| Pentagonal shore mask | 55 | 109 | 203 | 242 | 391 | 484 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Exact fixed bit cost | 12 | 15 | 12 | 15 | 12 | 12 |

The exact fixed cost for identifying which of the ten scales is present is **18**. All endpoints and all lower or upper orders are included, on both rails. Exactness is for fixed banks; the feedback optima are not claimed. In this template two wraps are also necessary for each split even with no faults: below 2M one unchanged raw word is shared across each split. For example the first-wrap region never separates vertices 2,7,9 (whose first wraps all exceed 2M), while some splits keep those three together; the other indistinguishable pairs are detected in the replay below.

## Exact regions, fixed optimization, and physical cells

The two order families have m_i=(a_i M+d_i)/b_i and m_i+12. For the second rail use d_i'=12(a_i−b_i)−d_i. The common root classes are M=223017 and M=148683 respectively modulo 371712, whose periods clear all affine denominators. The same argument works throughout the corresponding sufficiently large progressions.

Subtract the known parity of P from each raw answer, leaving the parity of its wrap count. Each wrap count jumps only at j m_i or j(m_i+12). Below 3M we only need j=1,2. Sorting these finitely many affine thresholds is exact for large M: sort by slope then intercept, and keep the lower-inclusive interval rule. The replay uses slope and intercept scaled by 242; at its sampled M even the largest intercept difference is less than M, so this order is certified and persists thereafter. The two rails give the same 28 nonconstant twenty-word columns. No quotient parity is approximated by a support mask.

For each pair of hypotheses with different target labels, demand at least three selected queries from their set of separating types. Drop any constraint whose type set contains another one. The branch-and-bound selects a still-deficient set and tries each of its types; every feasible extension must add at least one of them. Three copies of a type suffice for this optimization; keeping a fourth never improves feasibility. A disjoint family of deficient sets bounds the remaining cost. This is a relaxation of physical realizability because it grants three cells for every type, even in thin regions. Hence its optima are valid physical lower bounds. Each winning bank uses only wide regions (distinct endpoint slopes). Take three consecutive squares near the midpoint of each wide region; their gaps are O(√M), while the region widths are proportional to M. Thus the optimal banks are realized by distinct diagonal cells in the common square, on infinite progressions, with radius <√(3M). The exact replay verifies the exhibited cells at one root on each rail.

This complements the [three/five-cell wide-aperture votes](https://github.com/eliottcassidy2000/math/blob/e8ce32ff30a98503b8f7f4126fc4b664813eef6d/research/collatz-petersen-raw-parity-three-five-square-locators.md) and [six fixed single-strip cells](https://github.com/eliottcassidy2000/math/blob/d1e75c53f91a1755fb723a2befc8b0856f6b33c6/research/fermat-collatz-six-raw-parity-reads-and-petersen-third-endpoint.md). The trade is more individual reads for a much smaller wrap cap. It is not a pure incidence bank, an all-scale vote, or Collatz descent.

```js
const F=[[1,1,0],[21,11,102],[26,11,153],[27,22,51],[126,121,51],[156,121,357],[216,121,969],[336,121,2193],[16,11,51],[36,11,255]];
const D=242,U=(1<<20)-1, E=[[0,1],[0,2],[0,3],[1,4],[2,5],[3,6],[2,8],[3,9],[4,5],[5,6],[8,9],[1,4,9],[1,7,8],[3,6,9],[4,6,7]];
const mask=a=>a.reduce((s,i)=>s|1<<i,0), pop=x=>{let n=0;while(x){x&=x-1;n++;}return n;};
function cols(r){
 const F0=F.map(([a,b,d])=>[a,b,r===297?d:12*(a-b)-d]);let k=0,M0;
 for(;k<2*D;k++){M0=r+1536*k;if(F0.every(([a,b,d])=>(a*M0+d-b*r)%(1536*b)===0))break;}
 if(k===2*D)throw Error("CRT");
 const M=M0+D*1536*100000;
 const slots=new Map(), want=E.map(mask);
 for(let j=1;j<=30;j++)for(let i=0;i<10;i++){
 const [a,b,d]=F0[i], x=j*a*D/b;if(x>=31*D)continue;
 const start=j*d*D/b,end=start+j*12*D;
 if(!slots.has(x))slots.set(x,[]);slots.get(x).push([start,end,i]);
 }
 const by=Object.fromEntries(want.map(s=>[s,[]]));
 for(const [x,ss] of [...slots].sort((u,v)=>u[0]-v[0])){
  const Z=[...new Set(ss.flatMap(a=>a.slice(0,2)))].sort((u,v)=>u-v);
  for(let i=1;i<Z.length;i++){
   const lo=Z[i-1],hi=Z[i], P=Math.floor((x*M+lo)/D)+1;
   if(D*P>=x*M+hi)continue;
   const q=[0,12].map(g=>mask(F0.flatMap(([a,b,d],i)=>Math.floor(P/((a*M+d)/b+g))%2?[i]:[])));
   const s=q[0]^q[1];if(!(s in by))continue;
   const w=q[0]|q[1]<<10;
   if(!by[s].some(t=>t.w===w))by[s].push({w,x,lo,hi});
  }
 }
 return {M0, rows:want.map(x=>by[x])};
}
function fixed(Q,A){
 const B=U^A, out=[];
 for(let i=0;i<20;i++)if(A>>i&1)for(let j=0;j<20;j++)if(B>>j&1)out.push(mask(Q.flatMap((w,k)=>((w>>i)^(w>>j))&1?[k]:[])));
 let best=Infinity, chosen=0;for(let s=0;s<1<<Q.length;s++){let n=pop(s);if(n>=best)continue;
 if(out.every(v=>pop(v&s)>=3)){best=n;chosen=s;}}
 return [best,chosen];
}
function adaptive(Q,A,depth){
 const B=U^A,memo=new Map();
 function go(x,y,s,k){
  const z=x|y;if(!(z&A)||!(z&B))return true;if(!k)return false;
  const key=[x,y,s,k].join(":");if(memo.has(key))return memo.get(key);
  for(let i=0;i<Q.length;i++)if(s>>i&1){
   const m=Q[i],c=U^m,t=s^(1<<i);if(!(m&z)||!(c&z))continue;
   if(go(x&m,(y&m)|(x&c),t,k-1)&&go(x&c,(y&c)|(x&m),t,k-1)){memo.set(key,true);return true;}
  }
  memo.set(key,false);return false;
 }
 return go(U,0,(1<<Q.length)-1,depth);
}

function find(r){
 const M=(r===297?223017:148683)+D*1536*100000, FF=F.map(([a,b,d])=>[a,b,r===297?d:12*(a-b)-d]), P=[];
 for(const [a,b,d] of FF)for(let j=1;j<=31;j++)for(const g of [0,12]){
  const x=j*a*D/b, y=j*(d+b*g)*D/b;
  if(x*M+y<=31*D*M) P.push([x,y]);
 }
 P.push([0,0],[31*D,0]);P.sort((a,b)=>a[0]-b[0]||a[1]-b[1]);
 const splits=[55,109,203,242,391,484], votes=Object.fromEntries(splits.map(s=>[s,[]]));
 const types=new Map();
 for(let j=1;j<P.length;j++){
  const L=P[j-1],H=P[j],lo=Math.ceil((L[0]*M+L[1])/D),hi=Math.ceil((H[0]*M+H[1])/D);
  if(lo>=hi)continue;
  const s=[0,12].map(g=>mask(FF.flatMap(([a,b,d],i)=>Number(BigInt(lo)/(BigInt((a*M+d)/b)+BigInt(g))%2n)?[i]:[])));
  const mask20=s[0]|s[1]<<10,w=Math.floor(lo/M);
  if(!types.has(mask20)||types.get(mask20).w>w)types.set(mask20,{w,L,H,len:hi-lo});
  for(const B of splits)if(s[0]===s[1]&&(s[0]===B||s[0]===(1023^B)))votes[B].push([L,H,hi-lo]);
 }

 return [...types].filter(([s,t])=>t.w<=2&&s&&s!==U).map(([s,t])=>[s,{...t,M,FF}]);
}
function solve(rows,A,need=3){
 const constraints=[...new Set(Array.from({length:20},(_,i)=>Array.from({length:i},(_,j)=>((A===null?i%10!==j%10:(((A>>i)^(A>>j))&1)))?mask(rows.flatMap(([q],k)=>(((q>>i)^(q>>j))&1)?[k]:[])):-1)).flat())].filter(x=>x>=0);
 const C=constraints.filter(y=>!constraints.some(x=>x!==y&&(x&y)===x)), opts=C.map(x=>rows.flatMap((_,i)=>x>>i&1?[i]:[])).sort((a,b)=>a.length-b.length);
 if(opts.some(a=>!a.length))return null;
 let bestN=Infinity,best, memo=new Set(), c=Array(rows.length).fill(0);
 function go(n){
 if(n>=bestN)return;
 const k=c.join("");if(memo.has(k))return;memo.add(k);
 const bad=opts.map(a=>[a,need-a.reduce((v,i)=>v+c[i],0)]).filter(x=>x[1]>0);
 if(!bad.length){bestN=n;best=c.slice();return;}
 let lb=0,used=new Set();for(const[a,b]of bad)if(!a.some(i=>used.has(i))){lb+=b;a.forEach(i=>used.add(i));}
 if(n+lb>=bestN)return;
 let [a]=bad[0];
 const w=a.map(i=>[i,bad.filter(([t])=>t.includes(i)).length]).sort((u,v)=>v[1]-u[1]);
 for(const[i]of w){if(c[i]===need)continue;c[i]++;go(n+1);c[i]--;}
 }
 go(0);return [bestN,best?.flatMap((v,i)=>v?[[rows[i][0],v]]:[])];
}
const R=find(297),S=find(1227);
if(R.length!==28||String(R.map(x=>x[0]))!==String(S.map(x=>x[0])))throw Error("rail");
function physical(rows,chosen){
 const cells=new Set();
 for(const [s,n] of chosen){
  const {L,H,M,FF}=rows.find(x=>x[0]===s)[1];
  if(L[0]===H[0])throw Error("not a wide interval");
  const lo=L[0]*M+L[1],hi=H[0]*M+H[1], k=Math.floor(Math.sqrt((lo+hi)/(2*D)));
  for(let i=0;i<n;i++){
   const a=k+i,P=a*a;if(cells.has(a)||P>=3*M||P*D<lo||P*D>=hi||a>=M)throw Error("cell");
   cells.add(a);const t=[0,12].map(g=>mask(FF.flatMap(([aa,b,d],v)=>Number(BigInt(P)/(BigInt((aa*M+d)/b)+BigInt(g))%2n)?[v]:[])));
   if((t[0]|t[1]<<10)!==s)throw Error("raw");
  }
 }
}
const opt=[12,15,12,15,12,12,18];
[55,109,203,242,391,484,null].forEach((a,i)=>{
 const [n,chosen]=solve(R,a===null?null:a|a<<10);
 if(n!==opt[i])throw Error("optimum");
 if(solve(R.filter(([,t])=>t.w<=1),a===null?null:a|a<<10,1)!==null)throw Error("first-wrap veto");
 physical(R,chosen);physical(S,chosen);console.log(a,n,chosen);
});

```
