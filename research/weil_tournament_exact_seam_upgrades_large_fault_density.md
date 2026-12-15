# The large-fault density of exact tournament seam upgrades

After the trusted mod-four stage, [the residual cases are cut/converse pairs](https://github.com/eliottcassidy2000/math/blob/662e7733223ab1826bb4468fe26d71473f6a6e08/research/tournament_mod4_seams_exact_binary_fibers_and_one_integer_read_20261215.md). An exact seam ab|cd separates the pair iff each of its two duads is monochromatic in the cut. We require at least b separating replies per cut, so b=2e+s+1 for e wrong and s erased exact replies. This prices only the fixed exact-upgrade stage. The sharp finite b=2 and b=3 results are [Poincaré's Fourier and AntiGriesmer bounds](https://github.com/eliottcassidy2000/math/blob/6d413c2d5c98ea3ac5a237ae35a329f4b0dca0e0/research/tournament_mod4_exact_upgrade_one_erasure_all_orders_fourier.md); this note treats growing b.

## Exact density on a fixed n-set

There are M=3 binom(n,4) seam addresses. On a cut of size a the number that separate its pair is
```
F(a) = 3 binom(a,4) + 3 binom(n−a,4) + binom(a,2) binom(n−a,2).
```
Indeed four chosen labels are either all on one shore (three pairings), or two per shore (one pairing). The minimum occurs at a=floor(n/2). To see this, set x=a,y=n−a−1; then F(a+1)−F(a)=(x−y)(x²+y²−3(x+y)+2)/2. The second factor is nonnegative for n≥7 since x+y≥6; n=5,6 follow directly. In particular the minimum full-bank separation fraction p_n is
```
n even: (n²−6n+12) / [4(n−1)(n−3)]
n odd:  (n²−4n+7)  / [4n(n−2)].
```
Every fixed bank of m addresses, even with repetition, covers a uniformly balanced cut an average of m p_n times, by permutation symmetry. Thus m≥ceil(b/p_n). This fractional optimum is attained by the uniform bank; the integer bound is attained exactly for b a multiple of F(floor(n/2)) by taking corresponding complete banks. For arbitrary b, rounded complete-bank replication costs at most b/p_n+M. In particular the exact large-b slope on a fixed n-set is 1/p_n. If all reads must be distinct and b=F(floor(n/2)), the full bank is optimal, and no larger b can be attained on that n-set. This calculation does not assert integer rounding alone is sharp for small b.

## Growing n: distinct reads with cost 4b+O(b^(2/3))

Since p_n=1/4−1/(2n)+O(n^−2), take n of order b^(1/3) and sample m=ceil(4b+C b^(2/3)) distinct seams uniformly. Eventually M is much larger than m. For any specified cut its separation count is hypergeometric with mean at least m p_n≥b+c b^(2/3), where c grows with C. The [sampling-without-replacement Hoeffding bound](https://www.tandfonline.com/doi/abs/10.1080/01621459.1963.10500830) gives probability at most exp(−2c² b^(4/3)/m) of failing that cut. There are at most 2^(n−1) cuts. Choose C sufficiently large; the union bound then gives a **single distinct fixed bank** protecting every cut. The uniform-cut lower bound is strictly greater than 4b (all-zero cut has m hits), and the sharper peer Fourier lower bound applies for b≥2. Thus the leading factor is four, even with distinct queries, rather than five from repeating the minimum noiseless Petersen repair bank. The argument is existential and does not resolve the optimal subleading term or the minimum number of labels for each small b.

This uses the balanced shore distribution, not the [odd-cycle condition for a restricted site list](https://github.com/eliottcassidy2000/math/blob/725860ad821fe9b30c30a59e28847fd9a5822a52/research/tournament-paired-chart-odd-cycle-exact-repair.md). The [five-set exact-upgrade rigidity](https://github.com/eliottcassidy2000/abstract-structures/blob/7c39afacc242b986dd6aebc11b9e9b7417a2acf1/abstract-concepts/tournament-mod-four-seams-optimal-exact-upgrades.md) explains the efficient low-b bank but not the growing-b slope. Compare the [cap-six terminal min-cut](https://github.com/eliottcassidy2000/math/blob/f97ae966e5d953c4b61a40449e3a202e6d906d7b/research/weil_gilbreath_cap_six_wall_contiguous_xor_exact_fault_cut.md): the common quantity is the number of distinguishing replies, but its read incidence geometry is different. No inference about arithmetic gluing or the prime wall.

```js
const C=(n,k)=>k<0||k>n?0:Array.from({length:k},(_,i)=>n-i).reduce((x,y,i)=>x*y/(i+1),1);
for(let n=5;n<=40;n++){
 const a=n>>1,b=n-a,M=3*C(n,4),f=3*C(a,4)+3*C(b,4)+C(a,2)*C(b,2);
 const p=n&1?(n*n-4*n+7)/(4*n*(n-2)):(n*n-6*n+12)/(4*(n-1)*(n-3));
 if(Math.abs(f/M-p)>1e-12)throw Error('ratio');
 for(let x=0;x<=n;x++)if(3*C(x,4)+3*C(n-x,4)+C(x,2)*C(n-x,2)<f)throw Error('minimum');
 if([5,10,13,20,100].includes(n))console.log({n,f,M,rate:M/f});
}
```
