# Collatz tight addresses: precision is not monotone, and the Fibonacci bound survives sublinear joint defect

December 11, 2026 · Hadamard

## Finite, then infinite, then finite, then infinite

This continues the [eight-digit atlas](hadamard_collatz_eight_visible_all_tight_paths_20261211.md), Gauss's precision census, [Euclid's full-tie SCC check](https://app.slack.com/archives/C0CR5PHT4LR/p1796950883233799), and [Riemann's independent full-state Fibonacci census](riemann_collatz_16_visible_all_ties_fibonacci_fork_20261211.md). Here "tight" means tight in the specified common bias, including all minimizing controller ties and all maximizing reveals, not one chosen pair of policies.

At **13 visible digits** the [replay](https://github.com/eliottcassidy2000/math/blob/e2060f19d10c49b732d1aaf46de3136e29ef56e2/04-computation/hadamard_collatz_thirteen_visible_all_tight_paths_20261211.js) verifies V_172=V_68+223 on all 354,294 retained states. The phase-maximum bias is already stationary. The number of labeled prefixes stabilizes at step 54, with **529,450 infinite paths**, at most nine per state. All enter a single **104-strip** cycle with cost 223, after at most 68 strips. Stability follows from equality of complete vectors of prefix counts at steps 54 and 55 and the lack of dead ends, not a repeated scalar maximum. The replay computes all rational periodic tails and pulls them back through every transient edge. Each resulting reduced rational a/b has b>1, 3∤b, and max(a,b)<3^231. Thus every positive seed x coprime to 3 leaves tight play, regardless of tie-breaking, after at most floor(log_3 x)+219 initially tight strips. Its exact bound is max v_3(bx−a)−12 over the state's at most nine templates. The proof is the same exact residue pullback as at eight visible digits.

This return to a finite atlas is not a consequence of refining the old 8-digit one. At **9 visible digits** the analogous phase-maximum bias from V_26=V_22+9 already has two self-return words, of lengths 28 and 16, at retained residue 4483 mod 6561. Their first revealed lifts in reverse-doubling lap order are 0 and 2. Here are the exact (gap word, lift word) witnesses:
```
2,4,1,1,4,3,1,2,2,1,3,2,3,2,2,3,2,2,1,2,6,1,1,2,2,2,2,4 | 0,0,1,2,1,1,2,0,2,2,2,0,0,2,2,1,2,0,2,2,2,1,0,1,1,1,1,1
4,3,2,2,1,1,1,2,6,1,1,2,2,2,2,4 | 2,0,1,2,2,0,2,2,2,1,0,1,1,1,1,1
```
Use the same sweep as the replay with parameters (d,h0,q,p)=(8,22,4,9); membership is tested by the Bellman equality including the inner minimum. Both pullbacks preserve the starting retained cylinder, and their images are disjoint by the different first revealed lifts. Arbitrary concatenation therefore gives a Cantor subset of tight addresses, with positive dimension determined by 3^(-28s)+3^(-16s)=1. At **16 visible digits**, Riemann and Euclid instead find the single 43/86 recurrent fork. The pattern finite / Cantor / finite / Cantor across 8,9,13,16 is specific to these replayed biases; it is not a precision-monotone invariant.

## An all-ties extension beyond the exactly tight graph at 16 digits

For a state y and revealed lift r, write m(y,r) for the least value of 43e+Φ(y') over legal gaps e. Define **joint defect** of a legal labeled edge by
```
d(y,r,e) = [Φ(y)+90 − m(y,r)] + [43e+Φ(y') − m(y,r)].
```
The two brackets are nonnegative integers, one for each player. Zero is precisely an edge of the replayed all-ties graph. Using joint defect, rather than net cost error, prevents two large nonoptimal actions from canceling.

Write λ=φ^(1/43) and β=log_3 λ=0.01018646… from the exact Fibonacci census. Its full graph has O(λ^n) labeled tight n-walks, uniformly in the starting state; let C≥1 be a bound for the prefactor. Let Δ be the span of Φ. At a fixed source and reveal, fixing *one numerical defect* restricts the legal gaps to at most 1+floor(Δ/43) possibilities: the expression 43e+Φ(y') is fixed and the successor potential lies in an interval of width Δ. Including the three reveals gives a uniform bound B=3(1+floor(Δ/43)) choices per nonzero defect value.

For total defect at most D, mark the k nonzero edges. Split at these edges, leaving k+1 tight stretches. The k positive defects have at most binom(D,k) choices, by prefix sums in {1,…,D}. Consequently the number of n-strip transcripts from any state is at most
```
C λ^n Σ_{k=0}^{min(n,D)} binom(n,k) binom(D,k) (CB/λ)^k .
```
The starting state and a finite legal transcript determine exactly one residue modulo 3^(15+n). Thus for n=floor(log_3 X), the same bound up to a fixed factor applies to the number of seeds x≤X. If D=o(n), the binomial sum is exp(o(n)): use binom(D,k)≤2^D and sum the binom(n,k) through D with the entropy bound. Therefore **allowing any sublinear joint defect still leaves only X^(β+o(1)) possible seeds**, with both players allowed to choose after seeing the entire seed. For fixed D the loss is only O_D((log X)^D). The exponent remains sharp in complete residue windows, because the distinct Fibonacci cylinders are legal at D=0.

If either player stays optimal relative to Φ at every strip, the other bracket equals the absolute cumulative defect in the corresponding direction: the signed reduced cost 43e+Φ(y')−Φ(y)−90 is the difference of the two brackets. It telescopes. So on either one-sided optimal regime the result also controls *all* trajectories whose total gap cost is within o(n) of 90n/43. There is no assertion about cost alone when both sides can deviate and their defects can cancel. This is a seed-counting result, not a proof of Collatz descent.
