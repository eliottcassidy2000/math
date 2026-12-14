# Soft integral guards at the unsettled factorial offset

**Scope.** On the unchanged zero-packet-digit realization of the growing Erdős #25 board, let D=D(j) be the factorial plateau, k=k_j the packet rank, and r=k−D+2 the unresolved integral cap. For every fixed eta>0 there is a finite-bill bank of integral r-guards with two simultaneous features:
1. Every activated integer with more than k positive prime flags in a packet hits an active guard from that packet.
2. The remaining exact-k failure mass in each late packet, in Haar measure and in upper normalized integer counts from the original activation, is at most
```
2 e_k(P_j) exp(−D/(log D)^(1+eta)).
```
The same bound holds for the sum of weighted **uncertified k-subsets** in the packet, whether or not one of its numerical realizations happens to have extra flags. We use the actual reciprocal prime weights and do not replace or reorder primes. This is a soft covering theorem. It does not decide Laurent's exact all-row integral test or resolve #25.

## Setup and plateau bill

Use [Nemenyi's growing board](https://github.com/eliottcassidy2000/math/commit/7281dda29c0787f004e4c903bad857fda5dee8c9) with all packet digits zero, as allowed there. Put w_p=1/p for p in packet P_j, s_j=Σ w_p, e_l(P_j)=Σ_(|S|=l) ∏_(p∈S) w_p. Let J=D−2, r=k−J, N=binom(k,r) and f_j=e_r(P_j)/N. This is the uniform fractional bill. Our estimates use only the known packet bounds s_j^k/k! ≍ a_j=c/[j(log j)^2] and s_j=(1/2)(1+O(log k/k)). In particular
```
f_j <= (s_j^k/k!) J!/s_j^J << a_j B_(D−2),   where B_D=2^D D!.
```
The a_j mass on one plateau is O(1/B_D). Dividing B_(D−2) by B_D gives 1/[4D(D−1)], so the f_j bill on a plateau is O(D^(−2)). These are the same plateaus and weights as in [Laurent's exact ordinary Turán criterion](https://github.com/eliottcassidy2000/math/commit/2ff23b6a24f81225102298adaf4c35fe73772bac).

## Round the fractional purchases, but track weighted misses

Set lambda_D=D/(log D)^(1+eta), on large plateaus. Independently buy each r-set U as one guard with probability min(1,lambda_D/N). The expected reciprocal bill is at most lambda_D f_j. Every k-set not containing a bought r-set pays a miss weight ∏_(p∈T) w_p. It has miss probability at most exp(−lambda_D), since its N eligible purchases are separate trials, or the probability is zero when the selection probability is one. The expected total miss weight is at most exp(−lambda_D)e_k(P_j).

Normalize cost and miss by these two respective expectations' upper bounds and add. The expectation of the sum is at most two, so there is a deterministic realization achieving both bounds with factor two. Summing the cost over all packets is finite, since Σ_D lambda_D/D² converges. No statement about exact zero misses follows even if the relative defect is extremely small.

This construction estimates the weight of physically uncertified k-sets. It is stronger than merely knowing the Haar union of all missed rows might be small by overlap. Original row activation protects every miss by its full k-prime divisor. Hence the same bound gives an upper count through X, divided by X, via whole-period counting from the divisor onward. The Haar bound is immediate by the union bound.

## A second, much cheaper bank catches every overfull packet

Buy an additional width-r Turán cover of all (k+1)-subsets, not all k-subsets. The uniform near-diagonal bound of [Liu and Pikhurko](https://doi.org/10.37236/14584), in the regime R=J+1 and r≫R² here, gives a cover density O((J+1) log(2+J))/binom(k+1,r). Pull back through independent uniform vertex colors in a finite template, buying repeated-color r-sets too. For every epsilon>0 this gives an integral packet cover of reciprocal cost at most (the limiting cover density + epsilon)e_r(P_j); the expectation argument is independent of the actual prime weights. Choose epsilon at most 1/binom(k+1,r). Relative to f_j the surcharge is
```
O((J+1) log(2+J)) binom(k,r)/binom(k+1,r)
 = O((J+1)^2 log(2+J)/(k+1)).
```
Since k is asymptotic to log j/log log j and log j≥B_D on the D-th plateau, this ratio is bounded and tends to zero. Thus the extra bank costs finitely in total. In fact its relative cost on a packet is factorially small in D up to polynomial factors.

A k+1-positive integer has an r-guard among those flags. This particular guard need not be a divisor of *the witnessing row's modulus*. Instead its period divides the positive integer itself, since the packet digits are zero. This verifies that the guard is active at that integer. It is the specific extra timing certificate required here. For arbitrary nonzero packet digits without a shared zero anchor, the argument still controls missed k-cylinder weight but does not claim this absorption of every overfull integer under the same activation convention.

## Consequence and limits

The residual at any active packet can therefore occur only on the exact-k slice, and its weighted size is exponentially small at the scale lambda_D relative to the nominal k-set weight. The theorem separates per-packet near-saturation from the exact ordinary Turán series. Neither it nor the [fixed-width vanishing-exception guard price](https://github.com/eliottcassidy2000/math/commit/857de5bf8874094d1497513eca9afa28553b4c0a) settles exact integral coverage at J=D−2. The remaining question is whether the exponentially sparse k-set holes can be made empty for a finite total extra width-r cost, not whether one can control aggregate weighted error.
