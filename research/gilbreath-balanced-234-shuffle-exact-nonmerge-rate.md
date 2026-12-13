# The exact rare nonmerge rate for a balanced 2/3/4 shuffle

The [fixed-count 2/3 rate](https://github.com/eliottcassidy2000/abstract-structures/blob/ebc4cdbc67f16a8dd27b37036ccea91b89d5fa67/abstract-concepts/gilbreath-fixed-count-23-survival-rate-and-rail-memory.md) uses an even-run criterion. Introducing a third amplitude changes the surviving-midpoint language, but it still has a simple first-return decomposition. It gives an exact exponential rate and a clean comparison with IID. The [joint terminal shelf law](https://github.com/eliottcassidy2000/math/blob/e983dc9d1a7249c26570dcbc9281c893ad462c8d/research/gilbreath-shuffled-coprime-alphabet-joint-shelf-law.md) describes the typical adjacency event, not this exponentially rare failure event.

Uniformly shuffle n copies of each driver 2,3,4 and apply one common word to all initial heights in [0,4]. Let p_n be the probability that the final image is not an adjacent pair. Define
```
z* = (sqrt(65)−3)/14,
x* = 2(1−z*)/3,
y* = (1−z*) sqrt((1+z*)/3).
```
Then
```
lim p_n^(1/(3n)) = 1/(3 (x*y*z*)^(1/3)) ≈ 0.82404271445,
```
where x*y*z* means the product of the three starred coordinates. The IID rate at equal probabilities is approximately 0.82706476803, strictly larger. The comparison is asymptotic, not an ordering of every finite probability.

## Killed midpoint language and its excursion generating function

Until they coalesce, any originally adjacent same-parity pair remains two apart and its midpoint evolves by the same folds. It is killed when it hits zero. Full synchronization occurs exactly when all three originally relevant midpoints 1,2,3 are killed: the three adjacent pairs link each parity class, and their two common output values must be adjacent. For the surviving midpoint the weighted matrix, with the letters x,y,z marking 2,3,4, is
```
M = [[x,y,z],[y,z,0],[x+z,0,0]].
```
Starting and returning to midpoint 1, the first-return tiles are: 2; 42; 44; and 3 followed by j copies of 4 followed by 3, for every j≥0. They have generating function
```
K = x(1+z)+z²+y²/(1−z).
```
A surviving path that avoids 1 has only the z-loops at 2 available; from 3 its only surviving next state is 1. Thus whenever z<1 and K<1, the total weight of all surviving paths over all lengths and initial/final states is finite (decompose into entry, first returns, and exit). This sum may count a failure word more than once, which is harmless for a coefficient upper bound. Therefore the exponential growth of the balanced failure count per n is at most 1/(xyz) at any positive boundary point K=1, by first scaling its variables slightly inward.

On the boundary, y²=(1−z²)(1−z−x). For fixed z the maximum product occurs at x=2(1−z)/3 by differentiating x√(1−z−x). The remaining product is (2/(3√3)) z(1−z)²√(1+z); its derivative vanishes exactly at 7z²+3z−2=0 in (0,1). This proves the unique maximizing boundary point above.

## Lower bound at exactly balanced counts

At the maximizing point, make the first-return tiles a probability distribution by assigning each its monomial weight there (their sum is K=1). If a tile has counts v=(v_2,v_3,v_4), write p_v for its weight, distinguishing the ordered tile words. These counts have a common mean μ in the three coordinates: differentiating K in the logarithmic variables gives the three means, and the constrained maximum of log(xyz) makes them equal. The variance and entropy are finite because the long tiles have geometric probabilities.

First retain a finite menu containing 2,44,33,343. For each retained tile take floor(n p_v/μ) copies. The sum in each coordinate is at most n. For any fixed finite menu the omitted long tiles give positive slack of order n in the 3 and 4 coordinates (which they both use); any 2-deficit is nonnegative. All permutations of the chosen tile multiset survive from midpoint 1 and have unique boundaries at returns to state 1. Append a fixed padding sequence of first-return tiles: use 2 to fill missing 2s, 44 to fill 4s in pairs, and 33 to fill 3s in pairs. If the number of missing 4s is odd, use one 343 first, spending two of the surplus 3s. For odd n, leave one 3 for the final step 1→2, so the remaining 3 deficit is even. This pads the prefix to **exact** equal counts for every sufficiently large n, and appending the same padding to each compatible tile permutation preserves distinctness.

For the finite menu of mass P, denominator μ unchanged, the multinomial log count divided by n tends to [−Σ_menu p_v log p_v + P log P]/μ. Enlarging the menu gives full entropy /μ = −log(x*y*z*) by the equal coordinate means. This matches the upper exponent. Finally the total number of balanced shuffles is (3n)!/(n!)³, of per-tick root three, proving the probability rate.

For IID equal proportions, the positive scalar a with K(a,a,a)=1 lies in (0,1), and the Perron survival root of M(1/3,1/3,1/3) is 1/(3a). Equivalently a solves 1−2a−2a²+2a³=0. A positive diagonal point is not the unique product maximizer, hence the fixed-count rate is strictly smaller. This is the three-letter version of the rare-survival comparison, not an independence claim for consecutive prime drivers.

## Replay and comparisons

A direct subset DP counts failure words exactly, not the sum over surviving midpoints. It agrees with the literal full-height replay for n≤4. For n=1,2,3,4 the numerators are 5,48,445,5870; at n=60 the observed per-tick probability root is 0.82662575, consistent with a finite prefactor above the limiting rate. Compare [fixed-count parity memory](https://github.com/eliottcassidy2000/math/blob/ece04eb16f78de40e7934875523ed8200f58a253/research/gilbreath_shuffle_23_failure_terminal_shape_and_prefactor_20261213.md) for finer conditional data in the two-letter case, and [weighted CRT clocks](https://github.com/eliottcassidy2000/math/blob/cfff527de6eba9ac8655775c65463faac64cf103/05-knowledge/results/weighted_crt_20261018g.md) for retaining letter counts before quotienting. The [ordinary reset clock](https://github.com/eliottcassidy2000/math/commit/410fe9cab34327fe7120e9406a8586fb3f13cefe) has a different cap limit and no such fixed-composition rare-event conditioning.

```js
function maskStep(s,a){let r=0;for(let j=1;j<=3;j++)if(s>>(j-1)&1){let i=Math.abs(j-a);if(i>0)r|=1<<(i-1);}return r;}
function count(N){
 const memo=new Map(),B=N+1;
 function f(i,j,k,S){
  if(!S)return 0n;if(i+j+k===0)return 1n;
  const code=((i*B+j)*B+k)*8+S;
  if(memo.has(code))return memo.get(code);
  let z=0n;if(i)z+=f(i-1,j,k,maskStep(S,2));if(j)z+=f(i,j-1,k,maskStep(S,3));if(k)z+=f(i,j,k-1,maskStep(S,4));
  memo.set(code,z);return z;
 }
 const n=f(N,N,N,7);let d=1n;for(let i=1;i<=3*N;i++)d*=BigInt(i);
 for(let k=0;k<3;k++)for(let i=1;i<=N;i++)d/=BigInt(i);
 return [N,String(n),String(d),Math.exp((Math.log(Number(n))-Math.log(Number(d)))/(3*N))];
}
function literal(N){
 let c=0;
 function f(i,j,k,w){
  if(i+j+k===0){const x=new Set(Array.from({length:5},(_,n)=>w.reduce((b,a)=>Math.abs(b-a),n)));c+=+(x.size>2);return;}
  if(i)f(i-1,j,k,w.concat(2));if(j)f(i,j-1,k,w.concat(3));if(k)f(i,j,k-1,w.concat(4));
 }
 f(N,N,N,[]);return c;
}
for(let n=1;n<=4;n++)if(+count(n)[1]!==literal(n))throw Error(n);
const runs=[1,2,3,4,10,20,40,60].map(count);

console.log(runs);
```
