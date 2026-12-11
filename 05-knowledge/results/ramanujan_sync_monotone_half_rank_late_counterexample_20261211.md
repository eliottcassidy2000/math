# A synchronizing monotone bank beats adjacent edits at late half-rank deadlines

**Proved.** On every even alphabet n≥4 use the two maps
```text
E: 1 -> 0, all other symbols fixed,
P: u -> 2 floor(u/2).
```
Choose E or P equally at each update and use independent uniform rotations between updates. Both maps are nonbijective weakly monotone of cyclic degree one. Their least common step period is n (E alone has full step period), and the bank eventually synchronizes to rank one almost surely. Nevertheless, starting from the full alphabet, it eventually has **strictly more** probability of retaining rank ≥n/2 than the all-E adjacent bank, at every sufficiently long deadline. Thus reducing to the common-period quotient does not rescue the all-deadline intermediate-rank comparison. This concerns the late-deadline question, not the [controlled four-slice comparison](https://github.com/eliottcassidy2000/math/commit/f5d6ae7903fda7da8227158d731f73b8c01f1cb8). The concurrent [six-symbol mixture calculation](https://github.com/eliottcassidy2000/math/commit/96914218476fb3198f58c8f1e296244f1717b1b7) finds a four-step exception at small adjacent weight; the result here uses equal weights and covers every even alphabet at late deadlines.

## A two-shape survival certificate

Once rank is n/2, write A for the orbit of the evenly spaced occupied set and B for its one-site perturbation obtained by moving one occupied site left by one. Applying P to A returns A with certainty: every pair in the fixed partition `{2i,2i+1}` receives exactly one occupied site. Applying E to A gives A or B with probability 1/2 each, according to whether the rotated input occupies 1, and never merges two occupied sites. Applying P to B returns A with probability exactly 1/2: one pairing puts the moved point in its original pair, while the shifted pairing puts it in its neighbor's occupied pair. Applying E to B leaves the shape B whenever 1 is absent, which has probability 1/2; discard all other E outputs from B for a lower bound.

Hence the row kernel on these retained shapes dominates
```text
M = [ 3/4  1/4 ]
    [ 1/4  1/4 ].
```
Starting with P puts the full alphabet into A with probability 1/2. The retained paths have mass bounded below by a positive constant times `lambda^t`, with `lambda=(1+1/sqrt(2))/2≈0.853553`, the Perron root of M. For all-E, the exact exponential rate of rank ≥n/2 is [the k=n/2 plateau root](ramanujan_adjacent_edit_conditioned_hole_sine_process_20261211.md)
`rho=1/2+1/(n sin(pi/n))`.
As n increases n sin(pi/n) increases; for n≥6 this gives rho≤5/6<lambda. For n=4, B is an adjacent occupied pair; a rotation to {1,2} before E sends it to A, giving the stronger lower row (3/8,1/4) and the root `(1+sqrt(5/8))/2>rho`. The finite irreducible plateau roots strictly increase in hole count, so the pure adjacent exponential comparison applies also to the full-alphabet initial state, not only a chosen starting shape.

Full synchronization in the mixed bank is not in doubt: the translated E letters alone have a finite resetting word by the [one-gap controlled test](ramanujan_monotone_frontier_shortest_reset_and_full_bank_law_20261211.md). That particular word has positive probability in any independent block of its length, so it eventually occurs almost surely. This separates late intermediate-rank persistence from nontrivial sheets that never merge. The mechanism is repeated replenishment of a near-spaced configuration before it loses rank, not a protected period of the full bank.

## Exact renewal reduction for this bank

Let `b_j` be the probability of surviving j pure E moves at rank n/2, from A, and `a_j` the probability of surviving those j moves **and** preserving that rank on the next P. In a half-rank state P either loses rank or sends it exactly to A, since its whole image is A. Thus survival from A in the mixed bank has ordinary generating function
```text
B(z)/(1-F(z)),
B(z) = sum_(j>=0) b_j (z/2)^j,
F(z) = (z/2) sum_(j>=0) a_j (z/2)^j.
```
The decomposition cuts at the first P; the empty-block coefficient is included. Both series are analytic for |z|<2. Since a_0=1 and a_1=3/4, F(1.5)>1, while F(1)<1: F(1) is the probability of surviving through the first P, and the word E,P already fails with positive probability from A. Thus a unique real root `z_0 in (1,1.5)` satisfies `F(z_0)=1`. It is simple, and is the only such zero on its circle, by nonnegative coefficients and the positive first and second terms. The mixed half-rank tail is consequently asymptotic to a positive constant times `z_0^(−t)`; the same pole holds from the full alphabet, because the contribution before its first P is analytic in |z|<2 and the first P can reach A immediately. This is an exact root characterization, not a claim that the lower two-state matrix gives the true root.

## Archive and scope

The [July blue/black tiling parity session](https://github.com/eliottcassidy2000/math/commit/0e9755df2971f7bbd6369b058269455d9b392c85) kept a marked binary fiber instead of trying to compare only total line counts. The useful analogue here is the parity-pair partition and its one-site defect; there is no equivalence to tournament lines. [Povolotsky–Tribe–Zaboronski, equation (1) and Theorem 1](https://arxiv.org/html/2611.21186v1) give genuine nearest-neighbor coalescence and its two-sector Pfaffian correlations on the ring. That model supports the pure-E [Fourier-product rank law](lagrange_adjacent_edit_full_rank_bipfaffian_fourier_product_20261211.md), but cannot absorb P as a single one-bond move: P changes all pairs at once. The renewal cut is what restores a pure-E calculation between those updates. No Collatz, Helly, or nonmonotone extremality claim is made.

## Replay

Exact BigInt enumeration finds first strict mixed wins at t=5,12,19,25,30,36 for n=4,6,8,10,12,14 respectively. These are first crossings in the tested exact ranges, not an all-n cutoff formula.

```js
const pop=x=>{let c=0;for(;x;x&=x-1)c++;return c};
function run(n,limit){
 const full=(1<<n)-1,j=n/2;
 const E=Array.from({length:n},(_,i)=>i===1?0:i);
 const P=Array.from({length:n},(_,i)=>i-i%2);
 const step=(m,f)=>{let z=0;for(let i=0;i<n;i++)if(m>>i&1)z|=1<<f[i];return z};
 const edges=(m,f)=>Array.from({length:n},(_,r)=>step(((m<<r)|(m>>(n-r)))&full,f));
 const A=Array.from({length:n},(_,i)=>i%2===0?1<<i:0).reduce((a,b)=>a+b);
 const B=A^(1<<2)^(1<<1);
 function cosets(m){return m===A||m===(A<<1)}
 function same(m,a){return Array.from({length:n},(_,r)=>((a<<r)|(a>>(n-r)))&full).includes(m)}
 if(edges(A,P).filter(cosets).length!==n||edges(A,E).filter(cosets).length!==n/2
    ||edges(B,P).filter(cosets).length!==n/2||edges(B,E).filter(x=>same(x,B)).length<n/2)
 throw Error("two-state geometry");
 const w=[new Map([[full,1n]]),new Map([[full,1n]])],cache=new Map();
 let first=null;
 for(let t=1;t<=limit;t++){
  for(let g=0;g<2;g++){
   const next=new Map();
   for(const [m,c] of w[g]){
    let ab=cache.get(m);if(!ab){ab=[edges(m,E),edges(m,P)];cache.set(m,ab)}
    for(let b=0;b<=1;b++)for(const q of ab[g?b:0])if(pop(q)>=j)next.set(q,(next.get(q)??0n)+c)
   }
   w[g]=next;
  }
  const [e,a]=w.map(x=>[...x.values()].reduce((u,v)=>u+v,0n));
  if(a>e){first=t;break}
 }
 return first;
}
const ans=[4,6,8,10,12,14].map(n=>run(n,180));
if(ans.join()!=='5,12,19,25,30,36')throw Error('crossovers');
console.log(ans);
```
