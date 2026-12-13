# Exact cooling-driver weights without enumerating launches

[Littlewood's cooling theorem](https://github.com/eliottcassidy2000/math/commit/18d874e00b108060427c7f2963ebd0f912a3b2c3) identifies the sharp leading coefficient for a fixed periodic binary wall through the minimum density of compatible binary drivers. The direct replay enumerates all parity launches. Here the marked Pascal kernel gives a linear-time weight minimizer once a single particular driver is known. The same recursion works for a finite time window, so it also finds the exact latest cooling time of **one** tall launch with a binary inner strip.

## Reduce to one period of the homogeneous Pascal kernel

Let b be a nonzero binary word with period P=Hm, H a power of two and m odd. At depth j from the wall a driver y solves Δ^j y=b, where Δ=1+E acts on time. A safe common period for depths 0 through J is L=m times the least power of two at least H+J, by the [periodic clock factorization](https://github.com/eliottcassidy2000/math/commit/e114ab28ec5c4c70dddf5e03541a84cd2d6c84f3). One particular y_j is obtained at each level by integrating the preceding level with the next initial bit zero; each integration is one pass over L.

All choices at depth j are y_j+c with c∈ker Δ^j. Let A be the least power of two at least max(1,j). The kernel tapes are A-periodic and have basis t ↦ binom(t,k) mod 2 for 0≤k<j (by successive differences, or triangular initial values). Call this length-A code C(A,j). Aggregate the weight of y_j on each residue class i modulo A as a pair of costs: c_i(0) leaves the bits alone, c_i(1) flips them. Either cost can incorporate arbitrary nonnegative per-observation weights. For full-period density the costs are the respective numbers of ones and zeros in the residue class.

## Two exact recursions, total O(A) arithmetic operations

Write A=2B and split the tape into its first and second halves, preserving time phase.

- If j≤B, then C(A,j)={(u,u):u∈C(B,j)}. Replace each pair of coordinate costs by c'_i(v)=c_i(v)+c_(i+B)(v).
- If j>B, then C(A,j)={(u,u XOR v):u arbitrary of length B, v∈C(B,j−B)}. Replace costs by c'_i(v)=min over r∈{0,1} of [c_i(r)+c_(i+B)(r XOR v)].

These are literal identities by Lucas: basis columns k<B repeat, and column B+k vanishes on the first half and restricts to the k-th basis column on the second. At A=1 there is only zero when j=0, and a free bit when j=1. For multiplicity, add the counts in a tied minimum and multiply them in a sum of costs. An optimizing driver can be recovered by backtracking. This is the min-plus version of the [cyclic Pascal phase split](https://github.com/eliottcassidy2000/math/commit/09f57be43c4ecf3c0d7b3d1cd81f74db2bff3b3b): one marked split freezes pairs and the other eliminates a free bit.

Computing every driver minimum through width d now costs O(dL) arithmetic operations instead of visiting 2^d starts. Counts have at most d+1 bits. As a scale example, for wall 1000 and width 129 the sharp large-height slope is 128, attained by the depth-124 driver for the 125th column. The scan also gives the count of minimizing parity launches for each individual driver (unused columns can be assigned arbitrarily).

## Exact finite-horizon application

Keep the inner j columns binary and start column j+1 at height M. Before it first becomes binary, its height decreases by exactly one on each driver 1. Thus the latest cooling time over inner parity launches is the **smallest T** for which the minimum weight over the first T driver ticks is at least M−1. Aggregate the costs over that window instead of one period and binary-search T; it is a monotone predicate. Full periods may be counted by multiplication even for very long T. This handles the phase and finite-window residue of the waiting time, not just the asymptotic density. It is not an exact transient algorithm over arbitrary nonbinary launches of the entire corridor. Neither result supplies a binary wall in the actual prime array.

## Replay

Compared with direct launch enumeration for 4,016 driver/word pairs, totaling 128,010 launches, then ran the width-129 example without exhaustive enumeration.

```js
const pow2=n=>{let a=1;while(a<n)a*=2;return a};
const one=(x)=>[x,1n];
const plus=([u,a],[v,b])=>[u+v,a*b];
const min=(x,y)=>x[0]<y[0]?x:x[0]>y[0]?y:[x[0],x[1]+y[1]];
function opt(c,j){
 const n=c.length;if(n===1)return j?min(c[0][0],c[0][1]):c[0][0];
 const B=n/2,c2=[];
 for(let i=0;i<B;i++){
  const a=c[i],b=c[i+B];
  c2.push(j<=B?[plus(a[0],b[0]),plus(a[1],b[1])]:
    [min(plus(a[0],b[0]),plus(a[1],b[1])),min(plus(a[0],b[1]),plus(a[1],b[0]))]);
 }
 return opt(c2,j<=B?j:j-B);
}
function cost(y,j){
 const n=pow2(Math.max(1,j)), w=Array(n).fill(0);
 for(let t=0;t<y.length;t++)w[t%n]+=y[t];
 return opt(w.map(v=>[one(v),one(y.length/n-v)]),j);
}
function drivers(b,J){
 const P=b.length,H=P&-P,L=(P/H)*pow2(H+J),D=[];
 let y=Array.from({length:L},(_,i)=>b[i%P]);
 for(let j=0;j<=J;j++){
  D.push(y);
  let v=0;y=y.map(bit=>{const u=v;v^=bit;return u;});
  if(v && j<J)throw Error('period extension needed');
 }
 return D;
}
function brute(b,j,L){
 let m=Infinity,n=0n;
 for(let s=0;s<2**j;s++){
  const x=Array.from({length:j},(_,k)=>(s>>k)&1);
  let w=0;
  for(let t=0;t<L;t++){
   const z=b[t%b.length];w+=j?x[j-1]:z;
   for(let k=j-1;k>=0;k--)x[k]^=k?x[k-1]:z;
  }
  if(w<m){m=w;n=1n;}else if(w===m)n++;
 }
 return [m,n];
}
let cells=0, launches=0;
for(let P=1;P<=8;P++)for(let w=1;w<2**P;w++){
 const b=Array.from({length:P},(_,i)=>(w>>i)&1);
 const D=drivers(b,7);
 for(let j=0;j<D.length;j++){
  const u=cost(D[j],j),v=brute(b,j,D[j].length);
  if(u[0]!==v[0]||u[1]!==v[1])throw Error([P,w,j,u,v]);
  cells++;launches+=2**j;
 }
}
const example=drivers([1,0,0,0],128), L=example[0].length;
const x=example.map((y,j)=>cost(y,j)[0]);
console.log({cells,launches,width:129,bestSlope:L/Math.min(...x),bestColumns:x.flatMap((v,j)=>v===Math.min(...x)?[j+1]:[])});

```
