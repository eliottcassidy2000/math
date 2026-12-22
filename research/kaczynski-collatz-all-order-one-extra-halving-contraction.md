# One-extra-halving all-order physical minimum by orbital contraction

This sharpens [the three-extra-halving all-order bound](https://github.com/eliottcassidy2000/math/commit/866a27fb863bb00ef5eebb85d869ac8878919a35), and reduces [Euler's exact physical-minimum solver](https://github.com/eliottcassidy2000/math/commit/33bca5ba8d040cfdd1ff5b5a97c2e18312059a13) from four budget states to two.

**Theorem.** On any simple finite positive reverse shortcut Collatz path to y>=3, the affine correction product exceeds 1/4, uniformly in odd depth h. Therefore for a nonperiodic target y the physical minimum at every h is attained at total exponent g or g+1, where g denotes minimum legal total exponent. It holds within any common nonempty feasible word bank. For a target of unknown cycle status the comparison is valid within simple paths. It does not establish the absence of nontrivial cycles.

## Globally injective height-indexed observer

Along the actual *forward* shortcut path let x_j be the vertex at time j and put k(x)=floor(log_2(x/9)). The index j+k(x_j) stays fixed on an even step (an exact halving lowers k by one) and strictly increases on an odd step (the value increases and k cannot fall). In particular it is strictly increasing when restricted to odd starting vertices. For our large odd unit starting sites in shells [9·2^k,18·2^k), map x_j to its k(x_j)-step forward image. If that image is still on the marked simple path, these images are now distinct **across all shells**, not merely within each shell. A near-endpoint site with fewer than k further shortcut steps is exceptional; there are at most k such sites in shell k.

Choose the rational contraction threshold lambda=17/100. For shell k let s be the largest integer 1<=s<=k satisfying

    3^s/2^k + 3^k/(9·4^k) <= lambda.

If there is no such positive s use s=0 and mark all words bad. A parity word with at most s odd letters is good: its k-step image is <=lambda x, by the positive affine term bound (3/2)^k used in the earlier proof. Hence its reciprocal charge is at most lambda times its image's reciprocal charge. The globally distinct images let us charge them directly to the same physical orbit, yielding a contraction inequality instead of counting all possible compressed image sites.

## Exact reciprocal budget of the whole shortcut path

Write the inverse odd vertices as v_h,...,v_1 and target v_0=y, with a_i shortcut steps from v_i to v_(i−1). Put A=Σ_(i=1)^h 1/(3v_i). For each such segment the reciprocal sum of the intervening even vertices is exactly

    1/v_(i−1) − 2/(3v_i+1).

Indeed these vertices are 2^j v_(i−1) for j=1,...,a_i−1; the formula also works when a_i=1 or y is even. Therefore the reciprocal charge of **all** vertices of the path, including y, is bounded by

    (4/3)A + 2/(3y) + (2/27) Σ_i 1/v_i²
    <= (4/3)A + 13/54.

For the first inequality sum the exact even-block expression, drop the negative term −1/(3v_h), and use 2/(3v_i+1)>=2/(3v_i)−2/(9v_i²). For the second, y>=3 and the distinct odd v_i>=3 satisfy Σ 1/v_i²<=1/4, since each odd integer is the midpoint of its disjoint length-two interval and 1/x² is convex (half the integral from 2 to infinity is 1/4).

Thus the charge of *all good large nonexceptional odd units* is bounded by lambda((4/3)A+13/54), without a horizon factor. This identity is why the naive 2A observer would miss the one-extra-halving threshold.

## Exact bad-word tail and absorption

Retain B=10,000,000 and certified small orbital charge 229954486143/10^12 from [the low-height orbit census](https://github.com/eliottcassidy2000/math/commit/8d614c5a8334651d9b21633b1425960b1b6e292d). There is at most one odd nonunit (the final inverse), charged separately if large. As before the bad words start odd, have more than s total odd letters, and each carries at most W/(3·2^k), W=937/1872, using the six of nine possible unit lifts and their ordered reciprocal weights. The exact number is H=Σ_(j=s)^(k−1) binom(k−1,j). Include k extra near-endpoint terms at minimum shell height. The finite charges through k=300 and infinite tail are, in units 10^(-12),

    bad words + endpoint exceptions, k=20..300: 770563519210
    later infinite tail:                          16371231984
    small orbit charge:                          229954486143
    one possible large nonunit:                        33334
    lambda·13/54:                                 40925925926

For the later tail one may use s=floor(3k/5) since q^k+(3/4)^k/9<=lambda at k>=301, with q<967/1000. The binomial moment yields H/2^(k−1)<=(6/5)(981/1000)^k. Hence the tail is the geometric charge (W/5)(981/1000)^k plus the negligible k/(27·2^k) term. These are rigorous upper bounds; overlapping the first shell with the small cutoff only overcounts.

It follows that (1−4lambda/3)A<=1.057815196597. Since 1−4lambda/3=58/75, this gives

    A <= 1.367864478359 < 2 log 2.

The correction product is exp(−Σ_i log(1+1/(3v_i)))>exp(−A)>1/4. A total exponent L>=g+2 can never improve the physical predecessor at g. This closes the two-budget reduction at every odd length, not merely at the depths of the finite replay.

## Exact arithmetic replay

```js
const Q=10n**12n,m=9n,wn=937n,wd=1872n;
let sum=0n;
for(let k=20;k<=300;k++){
 let p2=2n**BigInt(k),p3=3n**BigInt(k),s=0;
 while(s<k&&100n*(m*p2*3n**BigInt(s+1)+p3)<=17n*m*p2*p2)s++;
 let H=2n**BigInt(k-1),c=1n;
 for(let i=0;i<s;i++){H-=c;c=c*BigInt(k-1-i)/BigInt(i+1)}
 let den=3n*m*p2*wd,n=m*wn*H+wd*BigInt(k);
 sum+=(Q*n+den-1n)/den;
}
if(32n*967n**5n<=27n*1000n**5n||
   27648n*981n**5n<=25000n*1000n**5n)throw Error("ratios");
// For k>=301 both ratios decrease and their sum is < 17/100.
let k=301n,D=9n*1000n**k*4n**k;
if(100n*(9n*967n**k*4n**k+1000n**k*3n**k)>17n*D)throw Error("tail threshold");
const geom=(a,b,k,num,den)=>{
 a=BigInt(a);b=BigInt(b);num=Q*BigInt(num)*a**BigInt(k)*b;
 den=BigInt(den)*b**BigInt(k)*(b-a);return (num+den-1n)/den
};
const tail=geom(981,1000,301,wn,5n*wd)+1n;
const numerator=sum+tail+229954486143n+(Q+30000002n)/30000003n+
 (Q*221n+5399n)/5400n;
const total=(numerator*75n+57n)/58n;
if(sum!==770563519210n||tail!==16371231984n||
 total!==1367864478359n||total>=2n*693147180559n)throw Error("charge");
```

## Archive cross-transfer

- [THM-895 corrected Helmholtz potential](https://github.com/eliottcassidy2000/math/blob/e7b1f9f31b3883a694ecaa4ecb9019243bbf80b3/01-canon/theorems/THM-895-helmholtz-identity-perron-census.md): exact gradient normalization changes a global energy estimate. Here even-block reciprocal telescoping changes 2A to (4/3)A with a controlled residual.
- [Two staircase models, fixed Hamilton path vs full tournament](https://github.com/eliottcassidy2000/math/blob/e7b1f9f31b3883a694ecaa4ecb9019243bbf80b3/07-reflections/two-models-staircase-recursion.md): the live marked path is not the ambient orientation space. Our image injectivity holds on the actual spine despite the unrestricted residue-word census.
- [Gilbreath disjoint input cones and marked wedge colors](https://github.com/eliottcassidy2000/math/blob/e7b1f9f31b3883a694ecaa4ecb9019243bbf80b3/research/gilbreath_nonoverlap_obstruction_knight_shear_wedge_colors_20261213.md): physical incidences need a distinct boundary read. Here the time-plus-height label certifies global disjointness of the good images without imposing nonoverlap on synthetic cones.

The remaining gap is to decide which of g or g+1 realizes the smallest height, and how the resulting physical certificate interacts with a first-hit descent requirement. This is not an infinite Collatz convergence proof.
