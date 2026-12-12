# The paired random sieve has an asymptotic half-length right-edge capacity

2026-12-12. Complements [the unconditional deletion scale](riemann_gilbreath_paired_sieve_unconditional_deletion_scale_20261212.md) and the [independent terminal-merge result](https://github.com/eliottcassidy2000/math/commit/41bfda9504415e42f749b3b235fb55f48e9f6c4a). In the paired model one can compute the leading next-gap budget, not just bound it by positive multiples of n. The new ingredient is that a pair with exactly one retained site supplies an **exact fair parity mark**, not merely a lower bound on either parity. A code-distance argument shows that almost all right-edge parity reads jointly sample enough of these marks.

Use the independent probability-1/2 [paired random sieve](https://github.com/eliottcassidy2000/math/commit/39cb86346bda8139f238cafb575d50ba485741b1) with 0<alpha<1/beta_2. For the intact prefix with n gaps, write r_t for the rightmost entry in row t, 0<=t<n. Then almost surely, eventually

    #{t<n : r_t is odd} = n/2 + O(sqrt(n log n)).

For every admissible alpha, almost surely every sufficiently late prefix has **exact** safe next-gap set [0, 1+sum r_t] intersected with the nonnegative integers. For alpha beta_2<1/2 we further get

    widest safe extra gap = n/2 + o(n).

The parity result applies throughout the interval of sieve cutoffs; only the half-length upper bound on the integer capacity uses the shallow condition. There is no independence assertion for actual prime residue words here.

## From paired occupancies to a masked Pascal code

List candidate pairs in reverse order from a specified endpoint coordinate, conditioning on that coordinate being retained. After the first pair, all complete pairs use fresh independent coins. Discard empty pairs. A nonempty pair is a singleton with probability 2/3 and a double with probability 1/3, independently from pair to pair; conditional on being a singleton, its retained endpoint is uniform over the pair. Because the two coordinates are adjacent, a singleton supplies one fair parity bit. The singleton parity marks are independent given the occupancy counts, while each double supplies two deterministic parities in its known order. The initial endpoint pair supplies at most two exceptional coordinates. If the available pairs are finite in the reverse direction, extend the count process by fresh synthetic pairs: the estimate for a real prefix is applied on the event where all its required sites exist before that extension. For a separately fixed retained start, one may drop that extra conditioning when bounding failure and pay a factor two.

Let P_j denote the parity of the j-th reverse occupied coordinate, with P_0 at the endpoint. The reverse gaps have parity P_j+P_(j+1) modulo two. Since absolute difference equals addition modulo two, the parity of r_t is the Pascal read

    R_(t+1) = ∑_(j=0)^(t+1) binomial(t+1,j) P_j mod 2.

Here the extra order is from taking consecutive differences of the occupied **sites**, not from an extra Gilbreath row. No independence of the gap parities is assumed.

For any specified set of M survivor indices, the probability that it contains no fair singleton is at most exp(−c M+O(1)), conditional on the endpoint. To prove this, keep at least half its indices separated by at least two, avoiding the initial exceptional coordinates. The subsequent occupancy tiling is a renewal word of pieces of length one and two. Conditional on the observations through a selected index, the next position may already be the second member of a double, but after one more step the probability of a fresh tile start is at least 2/3 under either initial state: a previous second member forces a start, and a previous start returns to a new start with probability 2/3. At a fresh start the singleton probability is 2/3. Thus each later selected index has conditional singleton probability at least 4/9. Iterate the bound on avoiding all these indices. It is legitimate to reveal whole tiles intersecting a previously selected position; the worst-case state at its successor only fixes whether that successor is the second member.

## Low-degree Boolean rows rule out sparse cancellations

Take L=ceil(log2(n+1)), so all n parity reads have masks indexed by L-bit integers. The Pascal mask at order r is 1_{j subset r}; in Boolean position coordinates j_l, this is the polynomial product of (1+j_l) over the zero bits of r. Its degree is L−s_2(r), where s_2 is the binary digit sum. Take s=ceil(4 log2(log n)). At most ∑_(i<s) binomial(L,i)=exp(O((log log n)²)) orders have s_2(r)<s. All remaining masks belong to the evaluation code of Boolean polynomials of degree <=L−s. A nonzero function of that degree has support at least 2^s. For completeness, the bound follows by induction on the number of variables: write f=f_0+x_L g; if g is nonzero, above each nonzero point of g the two slices differ, and g has degree one less. If g is zero, the two identical slices double the support. This is the elementary binary Reed–Muller minimum-distance bound.

Distinct Pascal masks are independent: their matrix indexed by successive orders and input positions is triangular with unit diagonal. Hence any nonempty XOR of the remaining masks is nonzero and covers at least 2^s survivor positions. Conditional on the tiling, the expected sign of the associated parity read is zero if the XOR touches even one fair singleton. The absolute unconditional expectation of such a product is therefore exp(−Omega(2^s)), uniformly over the proposed set of high-popcount orders and over the fixed retained endpoint. The support on the full Boolean cube causes no spurious extension: each Pascal mask of order r vanishes on ordinary indices j>r, so the XOR only uses positions between zero and n.

Let Z be the sum of the signs (−1)^R for the remaining orders, and h=ceil(log n). Expand E[Z^(2h)]. Tuples with all orders repeated an even number of times number at most (2h)^h n^h (pair them), and each contributes one. All other tuples contribute at most exp(−Omega(log⁴n)) in absolute value. There are at most n^(2h) of them. Markov at B sqrt(n log n), for sufficiently large fixed B, gives failure O(n^(−5)) or smaller uniformly at each endpoint. The discarded low-popcount orders add only n^o(1) regardless of their parity. Use the paired-sieve localization X=O(n log³n), union over eligible endpoint coordinates in that range, and Borel–Cantelli. This proves the asserted parity weight for all sufficiently large n of the original prefix, despite its endpoint being selected by the retention process.

## Turning the parity asymptotic into an exact safe interval

Use D=ceil(X^u) for alpha beta_2<u<1. The localization and tower argument of the [unconditional deletion note](riemann_gilbreath_paired_sieve_unconditional_deletion_scale_20261212.md) proves a binary row at d=ceil(D log²n): this only needs d=o(n) and summability of exp(O(D log n)−Omega(d)). The additional shallow condition in that note was used for dD=o(n), not for the binary row. The binary tail here therefore has n/2+o(n) ones, as discarding its first d parity reads loses only o(n).

For a new gap G, compose the right-edge folds x↦|x−r_t|. Read their preimages backward from the integer interval [0,1]. A step with reference r takes [0,L] back to [0,L+r] on nonnegative integers whenever 0<=r<=L. The binary tail grows the interval to [0,1+its number of ones]; this upper endpoint is asymptotic to n/2 and exceeds D=o(n). Consequently every earlier reference is admissible in this backward rule. The exact preimage is [0,1+sum r_t], with no holes.

In the shallow range choose u<1/2. Then the sum of the early integer entries exceeds their parity sum by at most dD=o(n); more explicitly the total sum differs from n/2 by O(sqrt(n log n)+D² log²n). This proves the half-length capacity. In particular the end-run construction can use any terminal merged gap >=(1/2+epsilon)n instead of the coarser 2n, for fixed epsilon>0, with the same O_alpha(n/log²n) omitted-sites scale.

Archive connections:
- [Reed–Muller on the tournament tiling cube](https://github.com/eliottcassidy2000/math/commit/3c3a18ed2781b76446a3ef83ba88103252eec476) suggested using the Boolean evaluation code's distance rather than trying to estimate each Pascal row's correlations individually.
- [Pascal boundary for counter-only Collatz flows](https://github.com/eliottcassidy2000/math/commit/b92c07a9bd5a8680e86d017377f303b796df275e) provides a separate example where a Pascal description becomes informative only after locating the appropriate input measure. Here it is a masked parity tape, not a Collatz measure.
- [Dyadic suffix law for additive Rule 90 and Nim fields](https://github.com/eliottcassidy2000/math/commit/5bd885122bac856bae849a201cfa2901fff175f9) suggested separating the exact linear read from its integer implementation. Here only the deep binary tail lifts parity to the actual integer fold.

The replay checks 65,808 nonzero combinations of Boolean Pascal masks through four bits.

```js
function replayCode(){
 let good=0;
 for(let L=1;L<=4;++L){
  const N=1<<L,pc=x=>{let n=0;for(;x;x&=x-1)++n;return n;};
  const rows=Array.from({length:N},(_,r)=>{let v=0;for(let j=0;j<N;++j)if((j&r)===j)v|=1<<j;return v;});
  for(let mask=1;mask<(1<<N);++mask){
   let v=0,s=L;
   for(let r=0;r<N;++r)if((mask>>r)&1){v^=rows[r];s=Math.min(s,pc(r));}
   if(pc(v)<1<<s)throw Error("distance");
   ++good;
  }
 }
 return good;
}
console.log(replayCode()); // 65808
```
