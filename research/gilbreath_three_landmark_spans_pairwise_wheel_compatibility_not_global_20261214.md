# Pairwise wheel compatibility is not global across genuine prime landmarks

[Euler's disjoint-span inverse](https://github.com/eliottcassidy2000/abstract-structures/blob/e5d02f95b85a0b811a1383e113fcaa9912981fb4/cards/marked-ray-escape/gilbreath-symbolic-wheel-inverse-disjoint-spans.md) keeps a single missed class at each wheel prime across all spans. That common choice is not a bookkeeping convenience. It cannot be replaced even by checking that **every pair** of individually optimal spans can share a wheel class. The obstruction already occurs with three adjacent spans of *actual consecutive prime landmarks*, on the wheel W=15.

This tests positive-composition perturbations on one fixed comparison sign row, with exact span sums and wheel admissibility. Altered labels in the witnesses are not required to be prime. The original tape is genuine; the problem solved is the wheel relaxation.

## Three spans and exact margins

Let d be the interior half-gaps, impose each span's sum exactly, and allow |delta_i|≤k with d_i+delta_i≥1. At a marked plus entry charge +delta_i toward the combined margin; negative entries supply the complementary mass. For wheel primes 3 and 5, a CRT class m mod 15 represents one missed residue per prime: every label p in the candidate span, including both landmarks, must have gcd(p−m,15)=1.

| Genuine prime block | Half-gaps | Plus indices (one-based) | Best local margin at k=1 | Missed CRT classes permitting it |
|---|---|---|---:|---|
| 43, 47, 53, 59, 61 | 2, 3, 3, 1 | 1 | 1 | 0, 12 |
| 61, 67, 71 | 3, 2 | 2 | 1 | 3, 9, 12 |
| 71, 73, 79, 83 | 1, 3, 2 | 1, 3 | 1 | 0, 9 |

In the third block delta_1+delta_3=−delta_2≤1 at radius one. The other two maxima are bounded by the radius on their sole plus index. The displayed sets are obtained by enumerating just the increments in {-1,0,1}, enforcing positivity and the exact span sums, and retaining gcd-compatible classes for the resulting positive labels. The replay verifies complete lists, not just positive examples.

The first and second sets meet at 12; the first and third at 0; the second and third at 9. All three have empty intersection. So **each pair attains its sum of local best margins**, yet the combined target 3 is impossible at radius one. Its true shared optimum there is 2. At radius two, the following positive labels share missed class 0 and give margins 1,0,2:

    (43,49,53,59,61), (61,67,71), (71,77,79,83).

Consequently the minimum wheel-admissible radius for the target 3 is **exactly two**. In particular 49 and 77 are composite; this example separates wheel admissibility from arithmetic realization even when the baseline anchors came from consecutive primes.

## Independent check of the symbolic inverse

For fixed m and k=Wq+W−1, the [four interval state](https://github.com/eliottcassidy2000/math/blob/004e7ca3ede890dde810b81df697f1ed88a4d374/research/gilbreath_wheel_chain_pareto_and_symbolic_radius_inverse_20261214.md) records lower and upper sums on each marked sign group. All residues occur on each driver at these radii. Within a sector of fixed lower-bound saturations, each retained state has common endpoint slopes, so Pareto pruning persists throughout the sector. Total-zero feasibility for a matching final rail simplifies to L_++L_-≤0≤U_++U_-. The two inequalities give one activation threshold. After activation the local margin is min(U_+,−L_-). Both bounds sit on the required W-rail, so no numerical rounding is missing.

Each state therefore contributes at most two line intervals, from a common set of two slopes per span. Between their start and end events the maximum intercept for each slope suffices. The maximum of those two lines changes active line at most once there. Maintain two max-heaps with lazy deletions to construct the local envelope in O(S log S) operations and O(S) pieces for S states in a sector. Merge the span envelopes and solve the affine target test between events at a common q. This reproduces [Ramanujan's independent two-slope bound](https://github.com/eliottcassidy2000/math/blob/9b3757e4d413f2db1cabed7d07143fc603b85877/research/ramanujan_gilbreath_multi_span_symbolic_radius_envelopes.md) and supplies the distinct three-span obstruction above. No Cartesian product of the span state sets is needed, but the shared missed residue **cannot** be optimized away. The replay uses simple intercept scans in each event interval instead of heaps; it independently checked 4,000 synthetic multi-span instances, 756 feasible. At the winning q one can recover the minimum k within its wheel block by integer binary search, then backtrack each span at that k for the same m.

The certificate is related to [joint switch legality](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/joint-switch-legality/README.md): even all two-way compatibility observations can retain the wrong global witness space. It is not a counterexample to actual-prime Gilbreath or a proof about Chan–Pak; the latter contributes the comparison-by-continuation idea, not an arithmetic transfer theorem.

## Replay

~~~js

const mod=(x,w)=>((x%w)+w)%w;
function gcd(a,b){a=Math.abs(a);while(b){[a,b]=[b,a%b];}return a;}
function dp(A,W,m,k){
 let B=new Map([["0,0",[[0,0,0,0]]]]),h=A.anchor;
 if(gcd(h-m,W)!==1)return [];
 for(let j=0;j<A.d.length;j++){
  const d=A.d[j],g=A.s[j]>0?0:2,lo=Math.max(-k,1-d);
  h+=2*d;const C=new Map();
  for(const arr of B.values())for(const x of arr)for(let r=0;r<W;r++){
   const l=lo+mod(r-lo,W),u=k-mod(k-r,W);if(l>u)continue;
   const z=x.slice();z[g]+=l;z[g+1]+=u;
   if(gcd(h+2*(z[0]+z[2])-m,W)!==1)continue;
   const key=z[0]+","+z[2],old=C.get(key)||[];
   if(old.some(y=>y[1]>=z[1]&&y[3]>=z[3]))continue;
   C.set(key,old.filter(y=>!(y[1]<=z[1]&&y[3]<=z[3])).concat([z]));
  }
  B=C;
 }
 return [...B.values()].flat().filter(x=>mod(x[0]+x[2],W)===0);
}
function sectorLines(A,W,m,q,Q){
 const k=W*q+W-1,n=A.d.length;
 let lp=0,lm=0,up=0,um=0;
 for(let j=0;j<n;j++){
  const unsat= A.d[j]-1>k;
  if(A.s[j]>0){up+=W;if(unsat)lp+=W;}else{um+=W;if(unsat)lm+=W;}
 }
 const out=[];
 for(const [L,U,M,V] of dp(A,W,m,k)){
  let start=0;
  if(L+M>0) start=lp+lm===0?Infinity:Math.ceil((L+M)/(lp+lm));
  if(U+V<0) start=Math.max(start,Math.ceil(-(U+V)/(up+um)));
  const end=Q-q;if(start>end)continue;
  const a=U,b=-M,v=up,w=lm,D=v-w,C=b-a;
  // First branch (the U line) on D*t<=C. Tie belongs to it.
  let a0=start,a1=end,b0=start,b1=end;
  if(D>0){const z=Math.floor(C/D);a1=Math.min(a1,z);b0=Math.max(b0,z+1);}
  else if(D<0){const z=Math.ceil(C/D);a0=Math.max(a0,z);b1=Math.min(b1,z-1);}
  else if(C>=0)b0=Infinity;else a0=Infinity;
  if(a0<=a1)out.push({from:a0,to:a1,a,v});
  if(b0<=b1)out.push({from:b0,to:b1,a:b,v:w});
 }
 return out;
}
function earliest(spans,W,m,T){
 const limit=Math.max(...spans.map(A=>A.d.reduce((z,x)=>z+x,0)));
 const Q=Math.ceil(limit/W),starts=[0,Q+1];
 for(const A of spans)for(const d of A.d)starts.push(Math.min(Q+1,Math.max(0,Math.ceil((d-W)/W))));
 const S=[...new Set(starts)].sort((a,b)=>a-b);
 for(let i=0;i+1<S.length;i++){
  const q=S[i],end=S[i+1]-q-1;
  const lines=spans.map(A=>sectorLines(A,W,m,q,q+end));
  if(lines.some(L=>!L.length))continue;
  const E=new Set([0,end+1]);for(const L of lines)for(const x of L){E.add(x.from);E.add(x.to+1);}
  const E0=[...E].sort((a,b)=>a-b);
  for(let k=0;k+1<E0.length;k++){
   const l=E0[k],h=E0[k+1]-1;
   const prices=lines.map(L=>{
    const B=new Map;
    for(const x of L)if(x.from<=l&&l<=x.to)B.set(x.v,Math.max(B.get(x.v)??-Infinity,x.a));
    return [...B].map(([v,a])=>({a,v}));
   });
   if(prices.some(L=>!L.length))continue;
   const cuts=new Set([l,h+1]);
   for(const L of prices)if(L.length===2){
    const [a,b]=L,z=Math.floor((b.a-a.a)/(a.v-b.v))+1;
    if(z>l&&z<=h)cuts.add(z);
   }
   const K=[...cuts].sort((a,b)=>a-b);
   for(let t=0;t+1<K.length;t++){
    const x=K[t];let a=0,v=0;
    for(const L of prices){
     const at=L.reduce((w,z)=>w.a+w.v*x>z.a+z.v*x?w:z);
     a+=at.a;v+=at.v;
    }
    const at=a+v*x;const y=at>=T?x:v?x+Math.ceil((T-at)/v):Infinity;
    if(y<K[t+1])return q+y;
   }
  }
 }
 return Infinity;
}
function spanBrute(A,W,m,k){
 const sum=A.d.reduce((z,x)=>z+x,0),n=A.d.length;
 if(gcd(A.anchor-m,W)!==1)return -Infinity;
 let best=-Infinity;function f(i,q,v){
  if(i===n){if(q===sum)best=Math.max(v,best);return;}
  const d=A.d[i];
  for(let a=Math.max(1,d-k);a<=Math.min(d+k,sum-q-(n-i-1));a++){
   if(gcd(A.anchor+2*(q+a)-m,W)===1)f(i+1,q+a,v+(A.s[i]>0?a-d:0));
  }
 }f(0,0,0);return best;
}
function brute(spans,W,m,T){
 const B=Math.max(...spans.map(A=>A.d.reduce((z,x)=>z+x,0)));
 for(let k=0;k<=B;k++)if(spans.reduce((s,A)=>s+spanBrute(A,W,m,k),0)>=T)return Math.floor(k/W);
 return Infinity;
}

const S=[
 {anchor:43,d:[2,3,3,1],s:[1,-1,-1,-1]},
 {anchor:61,d:[3,2],s:[-1,1]},
 {anchor:71,d:[1,3,2],s:[1,-1,1]}
];
const V=S.map(A=>Array.from({length:15},(_,m)=>spanBrute(A,15,m,1)));
if(JSON.stringify(V.map(v=>v.flatMap((x,j)=>x===1?[j]:[])))!=="[[0,12],[3,9,12],[0,9]]")
 throw Error("miss sets");
const joint=k=>Math.max(...Array.from({length:15},(_,m)=>S.reduce((s,A)=>s+spanBrute(A,15,m,k),0)));
if(joint(1)!==2||joint(2)!==3)throw Error("shared radius");
let seed=491734, feasible=0;
const rnd=n=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return (seed>>>9)%n;};
for(let i=0;i<4000;i++){
 const W=[3,5,7,15][rnd(4)],m=rnd(W),N=2+rnd(3),spans=[];let anchor=2*rnd(7);
 for(let j=0;j<N;j++){
  const k=2+rnd(3),d=Array.from({length:k},()=>1+rnd(6)),s=d.map(()=>rnd(2)?1:-1);
  spans.push({anchor,d,s});anchor+=2*d.reduce((y,z)=>y+z,0);
 }
 const T=1+rnd(11),got=earliest(spans,W,m,T);
 if(got!==brute(spans,W,m,T))throw Error(i);
 if(Number.isFinite(got))feasible++;
}
if(feasible!==756)throw Error("corpus");
~~~
