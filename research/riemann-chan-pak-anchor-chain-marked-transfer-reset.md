# A Chan–Pak anchor-chain tower with an exact 13-zero reset

The [aut-tower work](https://github.com/eliottcassidy2000/math/blob/d0c3b0db56c820e3532e690514a79b78ca545915/research/riemann-e2-perfect-rotation-first-complete-rung.md) distinguishes an abstract count from the marked state that determines future rungs. Here is a distinct explicit tournament family with a four-register transfer, an exact nontrivial rank-one reset, and a new realization of the [known synchronized sevenfold count ray](https://github.com/eliottcassidy2000/math/blob/main/research/riemann-chan-pak-unique-synchronized-sevenfold-common-tail-ray.md) on one shore.

## Ordered anchors and a four-register transfer

Start with a transitive order, mark anchors a₀,...,a_s in order, and put t_i ordinary vertices between a_(i−1) and a_i, with t_i>=0. Reverse only the anchor edge a_(i−1)→a_i for each consecutive pair. This tournament is strong with three or more anchors: the forward segment from the first to last anchor can pass through all ordinary vertices, and then the backward chain closes the spanning cycle. With two anchors a positive gap is enough.

Every directed nontrivial cycle uses exactly one contiguous backward run of anchor edges. In detail, a cut between consecutive anchors has a unique backward edge, the one joining those anchors. Any cycle spanning the cut must use it. Between its extreme anchors all those backward edges then form a single path, and the rest of the cycle is a forward path through some of the ordinary vertices. For a run of l backward edges and total ordinary room T, its length is l+1 plus the number of chosen ordinary vertices. An odd cycle requires that number to have parity l. For T>0 there are 2^(T−1) choices. For T=0 there is one choice exactly if l is even (then l>=2), and none otherwise. The possible missing forward direct edge for l=1 requires no correction, because l=1 needs a nonempty odd choice.

By the [Grinberg–Stanley odd-cycle expansion](https://arxiv.org/html/2307.05569#S7), each pack of vertex-disjoint odd cycles contributes 2 per cycle. Disjointness of backward runs means they share no anchors; the selected edge set therefore decomposes into separated contiguous runs. Its weight is the product of their weights: 2^T for a run with some ordinary room, 2 for a pure-zero even run, and 0 for a pure-zero odd run. The empty selection contributes 1.

Maintain (A,O,E,P), for no open run, open zero-only odd, open zero-only even, and an open run with positive ordinary room. On the latter category P already includes the weight 2^T; on a zero-only run the 0/2 is charged only when closing. Start (1,0,0,0) and put H=A+2E+P and S=A+O+E+P. The exact extension is
```
t=0:  (A,O,E,P) -> (H,A+E,O,P);
t>0:  (A,O,E,P) -> (H,0,0,2^t S).
```
The readout after any rung is H. A positive gap followed by another positive gap multiplies H by 1+2^t, but a zero uses a different carry. For example [1,0,2] has 29 paths and cannot be made by the [strong one-tail family](https://github.com/eliottcassidy2000/math/blob/b4e94f6e1bd067c4d84bf6f806d4fd3604f769dc/research/weil-chan-pak-one-marked-tail-exact-count-and-dyadic-clock.md): the endpoint lower bound in that family reduces this target to prefix lengths <=6, where direct checking finds none.

## Rank-one reset at a nonconstant rung

After any positive gap write the surviving state as (A,P), with O=E=0. Apply k zero gaps and then a new positive gap of weight w=2^t. At k=13 the exact two-state matrix is
```
[[2209,2632],[2632w,3136w]] = [47,56w]^T [47,56].
```
Thus after these ordinary graph extensions the marked ratio is literally reset to 47:56w, while the exact incoming covector 47A+56P survives. This is the first positive k with a rank-one matrix: before multiplying the second row by w, the determinants at k=1,...,13 are
```
−2,3,−1,−4,8,−5,−7,20,−18,−9,47,−56,0.
```
Repeat the same block and the Hamilton-path count multiplies by exactly 2209+3136w at every later block. This is a genuine exact-count tower step, but its multiplier is constrained; it does not implement a general prescribed digit or multiplication by seven.

## Same sevenfold ray from two different carry mechanisms

The anchor prefix [1,0,0] has state (5,3,1,2), hence (H,S)=(9,11). Appending a positive gap t gives 11·2^t+9. Its sevenfold companion is still the common-tail word `1 0^t 1100110`, whose [one-tail splice](https://github.com/eliottcassidy2000/math/blob/main/research/riemann-chan-pak-unique-synchronized-sevenfold-common-tail-ray.md) carries slope 77 and intercept 63. Both counts are exact for every t>=1, with different marked transfers. For example t=2 gives 53 and 371, t=3 gives 97 and 679, and t=9 gives 5641 and 39487. This gives a second physical realization of the first ray; it is not a new claim of prime abundance along it.

## Independent replay

```js
function step([A,O,E,P],t){
  const H=A+2*E+P;
  return t ? [H,0,0,2**t*(A+O+E+P)] : [H,A+E,O,P];
}
const H=([A,O,E,P])=>A+2*E+P;
const fast=w=>H(w.reduce(step,[1,0,0,0]));
function chain(ts){
  const n=1+ts.length+ts.reduce((a,b)=>a+b,0);
  const A=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>i<j));
  let u=0;
  for(const t of ts){const v=u+t+1;A[u][v]=false;A[v][u]=true;u=v;}
  return A;
}
function dp(A){
  const n=A.length,L=1<<n,D=new Float64Array(L*n);
  for(let i=0;i<n;i++)D[(1<<i)*n+i]=1;
  for(let s=1;s<L;s++)for(let i=0;i<n;i++)if(D[s*n+i])
    for(let j=0;j<n;j++)if(!(s>>j&1)&&A[i][j])D[(s|1<<j)*n+j]+=D[s*n+i];
  return D.slice((L-1)*n).reduce((a,b)=>a+b,0);
}
let checked=0;
function all(ts,n){
  if(fast(ts)!==dp(chain(ts)))throw Error(ts);
  checked++;for(let t=0;n+t+1<=10;t++)all([...ts,t],n+t+1);
}
all([],1);if(checked!==512)throw Error(checked);
let U=[1,0,0,0],V=[0,0,0,1],dets=[];
for(let k=1;k<=13;k++){
  U=step(U,0); V=step(V,0);
  const S=q=>q.reduce((a,b)=>a+b,0);
  dets.push(H(U)*S(V)-H(V)*S(U));
}
if(dets.join()!=="-2,3,-1,-4,8,-5,-7,20,-18,-9,47,-56,0")throw Error(dets);
for(let t=1;t<=12;t++)if(fast([1,0,0,t])!==11*2**t+9)throw Error(t);
```

The transfer is an exact construction grammar, not a coverage theorem. Congruence surjectivity from other tower families and this exact rank-one recurrence both leave the unrestricted Chan–Pak conjecture open.
