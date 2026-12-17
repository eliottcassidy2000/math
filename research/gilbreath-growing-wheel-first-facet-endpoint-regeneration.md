# The growing-wheel slope-two endpoint via a five-letter reset

The [two-wait construction](gilbreath-growing-wheel-first-defect-edge-two-wait-insertions.md) proves that the slope-two linear segment reaches at least 7/48 defects per eligible site. The [support-price transfer](https://github.com/eliottcassidy2000/math/blob/0ed833de6816806b28b734d43a899587756506a2/research/littlewood-gilbreath-wheel-defect-support-exact-rational-prices.md) identifies the limiting growing-wheel support function with the fair-color stream. The largest defect density δ_* on that limiting facet has the following exact regenerative expression and certified interval:
```
δ_* = E D / 21,
0.16891032 < δ_* < 0.16891875.
```
Here D is defined below by a first-occurrence computation with fair bits. A concurrent [shorter-reset certificate](https://github.com/eliottcassidy2000/math/blob/ca699e8e4701c451b626ffd071d53675bea04a2c/research/littlewood-gilbreath-limiting-first-facet-renewal-endpoint.md) gives the sharper numerical interval and proves convergence of the exact finite-wheel endpoints. This describes the endpoint of the **limiting tradeoff**, not the convergence of exact finite-wheel facet endpoints and not attainment by consecutive primes.

## Reset the full score, including defect tiebreaks

For the next expected gap a and last vertex color p, keep a score in state 2p+a. Selecting the next color c moves to 2c+(a XOR 1); skipping stays in place. At price 2−ε the score of a path is its primary score (gaps−2·defects) plus ε times its defect count. Store these as ordered pairs, compared lexicographically. The two increments for acceptance are (1,0) or (−1,1).

The word 00110 has the following max-plus transition rows, with one initial state allowed at a time and the columns in state order:
```
(4,0) ( 1,1) (2,0) (3,0)
(3,1) ( 0,2) (1,1) (2,1)
(2,1) (-1,2) (0,1) (1,1)
(5,0) ( 2,1) (3,0) (4,0)
```
The rows are translates of R=((0,0),(−3,1),(−2,0),(−1,0)). The table follows by applying the skip/accept update five times and can be checked directly. It holds as real-affine functions for 0≤ε<1/5, because primary scores are integers and the slope difference of two five-letter paths is at most five. Thus after this word the entire score vector, modulo a common scalar, is R independently of the incoming scores. The complementary word 11001 gives the color-complement of R.

From a reset, read fresh letters up to the first complete occurrence of either of these two words (do not reuse the preceding suffix). Let τ be that waiting time. From symmetry the cycle-length and scalar-increment law is the same from either reset state. The cycles therefore regenerate, and mean optimum support reward is expected scalar gain divided by E τ. To calculate E τ, at each time start one unit-stake fair doubling bettor on each of the two words; each bettor stakes its whole remaining bankroll on the next prescribed fair bit and stops at mismatch or completion. At the stop, the only remaining bettors correspond to prefix/suffix overlaps. The winning pattern has self-overlap lengths 1 and 5, and cross-overlap length 3 for the other pattern. The total payoff is 2+32+8=42 for either winner; two units were started per time, so E τ=21. Bounded stopping is valid by taking truncated times first: only the last five starts per pattern can have nonzero bankroll and τ has an exponential tail.

Let G(ε) be the scalar gain in one cycle started from R(ε), and D its right derivative at zero. For each finite word this gain is a maximum of affine functions. Its slopes lie in [0,τ+1], because the initial R has slopes 0 or 1 and each accepted defect adds one. Therefore dominated convergence gives the support derivative E D/21. At price 2 the support is 1/2 by the zero-defect rate and the two-deletion upper bound. The right derivative in ε of the support at ε=0 is the largest defect density among its maximizers: this follows by taking limit points of maximizing feasible pairs in the compact limiting region, or by the supporting-line formula for its closed convex hull. At fixed wheel the long-run region may be convexified by concatenating long scans at bounded switching cost, and the support transfer determines the limiting region. This proves the exact endpoint formula.

## Reproducible interval certificate

Enumerate fair prefixes up to T=240, aggregating exact counts by the normalized lexicographic score vector and the longest suffix that is a proper prefix of either reset word. For each active state carry both its number of prefixes and the sum of their accumulated secondary increments. Once a prefix hits either pattern, record its D (the normalized max slope accumulated so far) and stop that branch. For the first-hit probability P_T and its truncated reward D_T, the exact integer numerators over 2^240 are respectively:
```
P_T = 1766845871991586655181950113448837686364543832982715300125073961639133120
D_T = 6267212765845517178400988899655676562738557260528991027932810052939422268
```
The denominator 2^240 is 1766847064778384329583297500742918515827483896875618958121606201292619776. From every partial suffix the remaining expected wait is at most 21, since fresh searching is allowed and cannot find an earlier hit than continued searching. So the omitted expectation is between zero and (T+22)(1−P_T), using D≤τ+1. Dividing by 21 gives the reported interval. No floating-point transition enters this calculation.

A compact replay skeleton (integer pairs and BigInt counts):
```js
const words=["00110","11001"], R=[[0,0],[-3,1],[-2,0],[-1,0]];
const prefixes=["",...new Set(words.flatMap(w=>[1,2,3,4].map(i=>w.slice(0,i))))];
const K=prefixes.map(s=>[0,1].map(c=>{
 const t=s+c;if(words.some(w=>t.endsWith(w)))return -1;
 return prefixes.reduce((i,p,j)=>t.endsWith(p)&&p.length>prefixes[i].length?j:i,0);
}));
const cmp=(x,y)=>x[0]-y[0]||x[1]-y[1], max=(x,y)=>cmp(x,y)>=0?x:y;
function step(a,c){
 const b=a.slice();
 for(let p=0;p<2;p++)for(let z=0;z<2;z++){
  const i=2*p+z,j=2*c+1-z,e=+((p^c)!==z);
  b[j]=max(b[j],[a[i][0]+1-2*e,a[i][1]+e]);
 }
 const m=b.reduce(max);
 return [b.map(x=>[x[0]-m[0],x[1]-m[1]]),m[1]];
}
const key=(v,j)=>v.flat().join(",")+":"+j;
let A=new Map([[key(R,0),{v:R,j:0,n:1n,d:0n}]]), P=0n,D=0n;
for(let t=0;t<240;t++){
 const B=new Map();P*=2n;D*=2n;
 for(const a of A.values())for(let c=0;c<2;c++){
  const [v,r]=step(a.v,c), j=K[a.j][c], d=a.d+BigInt(r)*a.n;
  if(j<0){P+=a.n;D+=d;continue;}
  const k=key(v,j), old=B.get(k);
  if(old){old.n+=a.n;old.d+=d;}else B.set(k,{v,j,n:a.n,d});
 }
 A=B;
}
console.log(P.toString(),D.toString());
```
The reset is in the *observer's dynamic scores*, not in the integer Gilbreath array. It converts an unbounded lexicographic-state search into a regenerative series with explicit error control.

## There is an exponentially flat, but nonzero, turn past the first facet

Let S(λ) be the limiting support reward and use ε=2−λ>0. Write
```
g(ε)=S(2−ε)−1/2−δ_*ε .
```
There are positive absolute constants c,C such that, for all sufficiently small ε,
```
exp(−C/ε)  ≤  g(ε)  ≤  exp(−c/ε).
```
In particular the support is not affine on any interval just to the left of price 2, although every polynomial order of curvature at that price vanishes from that side. This is distinct from merely bracketing the endpoint.

For the upper bound, on a cycle of length τ the primary intercepts are integers and the slopes are between 0 and τ+1. So the lexicographic optimum is still exact while ε(τ+1)<1. On all other cycles the gain above the lexicographic affine line is at most ε(τ+1). The waiting time has an exponential tail (each disjoint five-letter trial hits one of the two reset words with probability 1/16). Taking expectations and dividing by 21 gives the upper bound, with a possibly smaller c absorbing constants.

For the lower bound, a cycle can be exactly `01 0^(2N) 1 00110`, for any N≥1: neither reset occurs before the final five letters. With initial normalized state R its lexicographic optimum is (8,0), whereas it has a feasible line (4,N+2). One can check this with the same four-state recurrence. After "01" the score vector is ((0,0),(1,0),(2,0),(−1,1)). After 2N zeros it is ((0,N+1),(1,N),(2,0),(−1,1)); taking two more zeros verifies the induction. The suffix "100110" yields optimum (8,0), and restricting its start to the two color-zero states yields (4,N+2). Choosing N=ceil(5/ε) makes the latter line exceed the lexicographic optimum by at least one. The cycle has probability 2^(−2N−8), and the gain above the lexicographic line is nonnegative on all other cycles. This proves the lower bound.

Equivalently, at defect density δ_*+h just beyond the end of the slope-two segment, the optimal retained density is below the continuation of that line by
```
Θ(h / log(1/h)).
```
Indeed the shortfall is sup_(ε≥0) (εh−g(ε)) by the usual support-line description; prices above 2 cannot contribute. At small h, prices bounded away from 2 cannot contribute either, since g(ε)/ε is nondecreasing and already positive for each small fixed ε. For the lower bound choose ε=c/(2 log(1/h)) and use the exponential upper bound. For the upper bound, ε≥2C/log(1/h) makes g(ε) dominate εh by the exponential lower bound, and all smaller ε contribute O(h/log(1/h)). This quantifies the turn beyond the limiting facet, with no model of prime independence assumed.
