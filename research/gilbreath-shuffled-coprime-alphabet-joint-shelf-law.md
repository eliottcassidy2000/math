# The shuffled joint terminal shelf follows the driver tail

The [two-amplitude shuffle law](https://github.com/eliottcassidy2000/math/blob/a15004163cef83fb02ac9793c10e0c4e4c996560/research/shannon_gilbreath_shuffled_two_amplitude_stationary_20261213.md) gives a typical comparison for one marked initial height when unit ticks are present. The [common-order obstruction](https://github.com/eliottcassidy2000/abstract-structures/blob/4a2f6f802bbb07dcf32e5a72b21e7d253bfc3424/abstract-concepts/gilbreath-uniform-shelf-chronology-versus-pointwise.md) warns that independent pointwise optima are not a joint certificate. Here is a joint law on the **entire interval** for a common random order, with neither a unit tick nor a coprime pair required.

Take a fixed alphabet S of nonnegative integer heights, with maximum H and gcd 1, and a multiset of n drivers supported on S. Assume each letter of a gcd-one subalphabet has a frequency bounded away from zero in the limit. Uniformly shuffle the drivers and apply the same folds x↦|x−A| to every initial integer in [0,H]. Write p for the empirical law of one driver, m=E_p A, and G_j=P_p(A>j). The full terminal image approaches the law supported on adjacent pairs:
```
P(terminal image = {j,j+1}) ≈ G_j/m,   0≤j<H .
```
There is an explicit total-variation error for this finite-n comparison. The label of each input parity is fixed by the bit Σdrivers mod 2: the even entrance goes to the member of that terminal parity, and the odd entrance to the other. In particular the chance that *every* entrance finishes at most K tends, for a convergent empirical law, to E min(A,K)/E A. For K=1 this is (1−p_0)/m, whereas the chance that just the entrance on the forced **odd** terminal rail is binary is (G_0+G_1)/m. The forced even rail has the same success probability as the full interval. No prime-driver distribution is asserted.

## Synchronize to adjacent heights without a unit tick

An adjacent same-parity pair, distance two, either merges when the driver equals its midpoint, or remains distance two and its midpoint follows the same integer fold. See the [marked midpoint rule](https://github.com/eliottcassidy2000/abstract-structures/commit/27d3a98b87d0bdda3ec026448929912f47fa764d). The reflected-walk essential-class lemma ([Peigné–Woess, Lemma 3.2](https://www.idpoisson.fr/peigne/wp-content/uploads/sites/27/2018/11/marchereflechie.pdf#page=4)) says that for a finite integer alphabet of gcd one the point chain on {0,…,H} is irreducible. Apply it to whichever gcd-one subalphabet is used; if its maximum is smaller than H, first use its largest letter repeatedly to put the real interval below that maximum. Alternatively use all of S when all letters have positive frequencies. 

In the full-gcd-one positive-frequency case, for each as-yet unmerged adjacent same-parity initial pair find a word driving its current midpoint to a driver, then apply that driver. The midpoint path has length at most H (a shortest simple path in a graph of H+1 states); the final merge costs one more tick. Previously merged pairs stay merged. There are H−1 such original adjacent pairs across the two rails. Therefore a fixed word W of length at most (H−1)(H+1) synchronizes the whole interval to adjacent values. Parity forces two different values, and the image of an integer interval under a fold remains an integer interval. One can use a much shorter word where available. For S={6,10,15}, no pair has gcd one, but (6,15,10) repeated five times sends [0,15] to {0,1}, reversing the two parity labels. If m=31/3 (equal frequencies of the three letters), joint binary probability is 3/31; odd-rail binary probability is 6/31.

## Adjacent-pair stationarity and a finite shuffle comparison

Once the state is an adjacent pair, it stays one. A driver a sends its lower endpoint j to j−a for a≤j, and to a−j−1 for a≥j+1. For the IID model with law p, G/m is an invariant probability of this pair chain. Indeed the incoming unnormalized mass at j is
```
sum_(a>=0) [G_(j+a) p_a + G_a p_(j+a+1)] = G_j.
```
Set G_(−1)=1 and substitute p_a=G_(a−1)−G_a: the two terms telescope. The normalization Σ_(j>=0)G_j=m is the integer tail formula for the mean. This is the half-integer lattice reflected walk; the joint shelf law is a direct way to use its stationary mass, instead of conditioning stationary point marginals separately.

Couple the last L≤n ticks of the random fixed-count shuffle to L IID drivers drawn with the same empirical frequencies. Sampling named positions with replacement differs from without replacement with probability at most L(L−1)/(2n). Start an IID reference adjacent pair in law G/m at the beginning of that tail. On matching tails that contain W, both processes agree as unordered pairs immediately after W, regardless of the actual entrance interval into the tail: the reference pair and every actual height lie in [0,H] and its two members already have opposite parities. The common suffix preserves equality. If w is the length of W and ρ=∏_(a in W)p_a, the probability of no W in the disjoint length-w blocks of the IID tail is (1−ρ)^floor(L/w). The claimed total-variation bound is
```
L(L−1)/(2n) + (1−ρ)^floor(L/w).
```
For a fixed positive-frequency synchronizer and L of order log n this is O(log² n/n). In the unit case use H−1 consecutive units, or use the [known shorter two-amplitude Euclidean word](https://github.com/eliottcassidy2000/abstract-structures/blob/d4a80909299f210f69e4703eb68099dd766d9bbf/abstract-concepts/gilbreath-shortest-two-amplitude-cooling-christoffel.md) when applicable. This proof does not assume stationarity of either parity rail separately or that the empirical counts give an aperiodic process.

The [biased IID reset-clock law at growing cap](https://github.com/eliottcassidy2000/math/commit/410fe9cab34327fe7120e9406a8586fb3f13cefe) is a different limit: it records *when* synchronization happens, rather than the stationary *location* afterwards. The [all-hot cap clock](https://github.com/eliottcassidy2000/math/commit/3334966cbf3da7e6d3fee31397b030efd0f01c26) optimizes words, whereas here the words share one fixed driver alphabet and need only occur in the shuffled suffix. Neither model licenses randomizing the actual order on a consecutive-prime diagonal.

## Exact integer checks

The replay tests stationarity for every alphabet of maximum 2 through 10 with one set of positive integer weights (2,044 cases), and checks the constructed synchronizer on every gcd-one alphabet in that group, including 942 without a unit.
```js
const gcd=(x,y)=>y?gcd(y,x%y):x;
function shortest(m,S,H){
 if(S.includes(m))return [m];
 const Q=[[m,[]]],seen=new Set([m]);
 for(const [x,w] of Q)for(const a of S){
  const y=Math.abs(x-a);if(seen.has(y))continue;
  const z=w.concat(a);if(S.includes(y))return z.concat(y);
  seen.add(y);Q.push([y,z]);
 }
 throw Error([m,S,H]);
}
function sync(S,H){
 let x=Array.from({length:H+1},(_,i)=>i),w=[];
 for(let j=0;j+2<=H;j++){
  if(x[j]===x[j+2])continue;
  const s=shortest((x[j]+x[j+2])/2,S,H);w.push(...s);
  for(const a of s)x=x.map(y=>Math.abs(y-a));
  if(x[j]!==x[j+2])throw Error("not merged");
 }
 if(Math.max(...x)-Math.min(...x)!==1)throw Error("not adjacent");
 return w;
}
let count=0,longest=0,nounit=0;
for(let H=2;H<=10;H++)for(let b=0;b<1<<H;b++){
 const S=Array.from({length:H+1},(_,i)=>i).filter(i=>i===H||(b>>i&1));
 const c=Array.from({length:H+1},(_,i)=>S.includes(i)?i+2:0);
 const G=c.slice(1).map((_,i)=>c.slice(i+1).reduce((s,y)=>s+y,0));const Z=Array(H).fill(0);
 for(let j=0;j<H;j++)for(const a of S){
  const v=Math.min(Math.abs(j-a),Math.abs(j+1-a));Z[v]+=G[j]*c[a];
 }
 const total=c.reduce((s,y)=>s+y,0);
 if(Z.some((v,i)=>v!==total*G[i]))throw Error([H,S,Z,G]);
 if(S.reduce(gcd,0)===1){const W=sync(S,H);longest=Math.max(longest,W.length);if(!S.includes(1))nounit++;}
 count++;
}

console.log({count,longest,nounit,example:sync([6,10,15],15)});
```
