# The surviving Smith digits of hidden cyclotomic powers

This simplifies [Euclid's full itinerary rule](https://github.com/eliottcassidy2000/abstract-structures/commit/8070e6da0a90b10ccb97ce7544fa6d64b1298114) using [the strict-ascent budget](https://github.com/eliottcassidy2000/math/commit/3ea6e8cc6a50e0b41292485e6b54cd41e49f6855). [Ramanujan independently obtained the same clipped profile and composite split](https://github.com/eliottcassidy2000/math/commit/2f558a21b9534c69772b239ab3033d97995bf6be). The additional consequences here are a closed digit sum and an inverse recovery rule from the block ranks.

Fix a prime p and rational precision p^k. In the block of K^r from depth a to depth b (r>=1), the Smith coordinate group of index h, 0<=h<=min(a,b), has phi(p^h) coordinates. Write c(g)=(k-g)_+, and find the cheapest path
```
h=i_0 < i_1 < ... < i_r=b,
```
where the r targets i_1,...,i_r must be occupied depths, but the starting cutoff h need not be occupied. Sum c(i_t-i_(t-1)) along the path. Then the group is p^e times the residue ring at each of those coordinates, with e the cheapest path cost clipped at k (no path means e=k). In particular, subject only to h<=a, the exponent is independent of the source a. The same proof works with arbitrary multiplicity per depth.

**Why the cutoff can be chosen in advance.** A surviving term entering a block at level i has form p^v N_(L,i) f with remaining budget k-v<=i-L. A later generator that selects a smaller cutoff l<L pays i-L and kills it. Hence the minimum effective cutoff is set by the first step, and later steps ascend strictly. For cutoff L and chosen target itinerary, the least first cost is c(i_1-L); thereafter the least cost is c(i_t-i_(t-1)), attained by using the incoming level as the cutoff of the individual upward transfer. The output spans the full scaled transfer module with effective cutoff L (put the arbitrary polynomial on the first factor). These transfer modules are nested saturated summands in the basis from repeated monic cyclotomic division, so the hth group sees all L>=h. Among those, taking L=h gives the weakest first-step cost and no fewer permissible itineraries. Conversely that choice is realizable because h<=a. This proves the simplified profile and is why Euclid's auxiliary cutoff variable no longer needs a separate path search.

**Closed form on a complete ladder.** If all depths through b are present, the e_h are
```
e_h = min(k, (rk - (b-h))_+).
```
Indeed, distribute b-h among r positive gaps, up to k per gap before using any surplus. If there is no such composition then the expression is already clipped at k. The total number of base-p digits in the block is therefore
```
sum_(1<=u<=k, b-(r-1)k-u>=0) p^min(a,b-(r-1)k-u).
```
To get it, count the contribution of each surviving precision digit once and sum phi(p^h) through its last accessible level. For instance on a complete ladder through depth four at precision p^2, in the depth-4 to depth-4 block, K^1, K^2, K^3 carry p^3+p^2, p+1, and zero digits, respectively. From depth zero to depth four, the same powers carry two, two, and zero digits.

**Composite cycles.** This profile also refines [Littlewood's coprime-sector decomposition](https://github.com/eliottcassidy2000/math/commit/f99c07d73e665571f9adae1bb187cba5f187b476). Over Z_p, the prime-to-p cyclic part is a finite étale algebra. Its factor for primitive dth roots, d prime to p, is a product of unramified integer rings of total Z_p rank phi(d). Units from character projections and permutation coordinates do not change p-adic Smith exponents. On each factor keep exactly those depths whose orbit's prime-to-p part is divisible by d, and use the same path formula. For a source and target with prime-to-p parts m and n, only d dividing gcd(m,n) contribute, with multiplicity phi(d). The depth-zero reference in the formula is a cutoff and does not require a fixed port. Thus different tame sectors may have different survival times even on the same port bank. Their maximum is the trivial sector, since it contains every occupied depth. This extends the profile to arbitrary cycle lengths without identifying all sectors or a global shtuka.

## Recovering a sparse ladder from hidden block ranks

Let b be the highest positive occupied depth in one tame sector, and let a>=b be the source depth (one may simply use the b-to-b block). Write the distinct positive occupied depths in decreasing order as d_1=b>d_2>...>d_s. At precision p, the dimension of that single block of K^r is
```
rank_Fp (K^r)_(b,a) = p^(d_r-1)     for r<=s,
                       0            for r>s.
```
At k=1 every positive gap is free. A cutoff h is retained at power r iff there are at least r occupied targets above h on a path ending at b, equivalently h<d_r. Summing phi(p^h) from h=0 to d_r−1 gives precisely p^(d_r−1). Thus the ranks of the successive hidden powers recover the entire positive depth set by taking base-p logarithms and adding one, without any labels on coordinates or a ladder-completeness assumption. Level zero itself is intentionally invisible to this invariant. Multiplicity of a level is not determined by a single marked block. Applied to the trivial tame sector this recovers the full bank's set of positive p-adic depths; applied sector by sector it detects which depths a nontrivial tame character omits. This is a Ferrers-type conjugacy: height at cutoff h counts available later depths, and the rank at power r reads the cutoff where height drops below r.
