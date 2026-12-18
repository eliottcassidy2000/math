# Sharp worst-prior information loss under nested interval output bins

In the continuum suffix channel, Q ranges over [a,b] and U given Q is uniform on [0,Q]. A partition keeps [0,a) lossless and bins the remaining range by n intervals. Compare I(Q;U) with I(Q;bin(U)) at the same arbitrary prior and let I_n be the worst loss. In a nested schedule each step adds one cut and retains all past cuts. Write L=log(b/a)>0. The exact universal optimal limsup is

    inf_nested limsup_n e n I_n/L = 1/log 2.

In particular the [depth-dependent vanishing-bias schedule](https://github.com/eliottcassidy2000/abstract-structures/blob/75891e775584f07bf4e78a17b30a3088cc6c0d5d/abstract-concepts/gilbreath-nested-deadlines-attain-universal-infimum.md) attains the sharp worst-prior constant. This answers the universal question left open by the [calculation for that particular schedule](https://github.com/eliottcassidy2000/math/blob/a7873677822c958d2e2bcc5bd57aa79c54ea4d9a/research/gilbreath-nested-bank-worst-prior-information-loss.md). The conclusion is about nested interval quantizers, not arbitrary encoders.

## Finitely many oversized bins may escape a single-budget test

Normalize log widths to sum to one and write C=limsup e n I_n/L. If C=∞ there is nothing to prove. Otherwise the [exact single-bin lower bound](https://github.com/eliottcassidy2000/math/blob/2a1a3643eb71d0a2ece91352b45447d94b0b4fe5/research/gilbreath-output-compression-exact-single-bin-minimax.md) implies that every normalized width is at most K/n for a fixed K, as the ratio of single-bin loss to its log width has a positive minimum over (0,L]. Moreover, for any b_0>C, the count of bins of normalized width ≥b_0/n is bounded uniformly as n grows. If that count tended to infinity on a subsequence, the [subcollection prior](https://github.com/eliottcassidy2000/math/blob/a930aa0fefd0b79c78aa4850de818f6f5414cff3/research/weil-gilbreath-deadline-all-interval-quantizers-minimax.md) on those bins would give

    I_n ≥ L b_0/(e n) − O_L(n^(−2)) − O_{L,K}(1/(n·count)),

contradicting the choice of b_0. This argument allows a bounded number of larger bins at every single budget; it does not assume largest-gap control at the sharp constant.

## Oversized ancestors cannot carry diverging entropy

Fix a_0>b_0>C and choose γ>1 with a_0/γ>b_0. Split insertion times into blocks [N_i,N_(i+1)), N_i=floor(γ^i), ignoring finitely many initial repetitions. Call a split at time n large if its parent has normalized width >a_0/n. Within such a block every parent of a large split descends from a bin of width >b_0/N_i at the block start: the parent width is >a_0/N_(i+1)>b_0/N_i for large i, and ancestry never increases width.

There are only boundedly many such starting bins. Each has mass ≤K/N_i. Its entire further fragmentation within the block gains at most its mass times log(1+N_(i+1)−N_i) in length entropy, even if it is split very unevenly many times. Thus the sum of entropy gains from all large splits in block i is O(log N_i/N_i). These bounds are summable. This is the step that turns a single-budget cardinality obstruction into a restriction on every nested schedule.

If H_n is the entropy of the normalized widths, the bound K/n gives H_n≥log(n/K). All remaining splits gain at most (a_0/n)log 2 each, because a binary split has conditional entropy at most log 2. Together with the finite total contribution of large splits this implies H_n≤a_0(log 2)log n+O(1). Therefore a_0≥1/log 2. Let a_0 and b_0 fall to C. This proves the lower bound, without a longest-gap assumption or any phase limit for the competing schedule.

For the upper bound, the attaining nested schedule has maximal normalized gap (1+o(1))/(n log 2). The [uniform reconstruction KL bound](https://github.com/eliottcassidy2000/math/blob/a12247c9d19313d66ae963b628f21270e9faf380/research/gilbreath-deadline-output-exact-bin-budget.md) is at most the largest log gap divided by e plus an error quadratic in it. Actual information loss is no greater than this reconstruction bound, uniformly over priors. Thus its limsup equals the lower bound. This result does not apply to actual prime gaps.

## Finite windows and rigidity for the information criterion

The unquantified sharp constant and the ancestor argument were independently obtained by [Parmenides](https://github.com/eliottcassidy2000/math/blob/92a032d96dd08912a44962a5fbd27d4244cdb6bf/research/gilbreath-nested-output-worst-prior-information-sharp-ratio.md). Keeping the constants in that argument gives a finite-window estimate: with m sufficiently large and N≥2m,

    max_(m≤n≤N) e n I_n/L
       ≥ 1/log 2 − O_L(sqrt(log m/m) + 1/log(N/m)).

To verify this, let C be the window maximum. We may assume C≤2/log 2, otherwise the result is immediate. The single-bin estimate supplies a common K depending only on L and this upper bound, so every gap at every n in the window is ≤K/n. For 0<η<1, the count of bins ≥(C+η)/n is at most O_L(1/η) if nη exceeds a fixed constant: use the subcollection bound with d=L(C+η)/n, D=LK/n, subtract C L/(en), and absorb its O_L(n⁻²) term into ηL/(2en).

Start geometric blocks at m with common ratio γ=1+cη for a sufficiently small absolute c; with integer rounding included, a split larger than (C+2η)/n must descend from one of those oversized bins at the start M of its block, provided mη is large. The ancestors' total mass is O_L(1/(η M)). Hence all such splits in the block gain O_L(log M/(η M)) entropy. Summing the geometric progression gives O_L(log m/(η² m)) for the entire window. The other splits contribute at most (C+2η) log 2 times the harmonic sum from m to N−1. The window starts with entropy ≤log m and ends with entropy ≥log(N/K). These inequalities prove

    C ≥ 1/log 2 − 2η − O_L((1 + log m/(η²m))/log(N/m)).

Choosing η=sqrt(log m/m) gives the claimed estimate.

At an asymptotically sharp information schedule, there is also an analogue of the cubic-cost cut rigidity: the split proportion tends to 1/2 and n times the selected normalized width tends to 1/log 2, in logarithmic probability. For each fixed a_0>1/log 2, the total entropy on cuts above width a_0/n is finite by the ancestor argument. If z_n=nΔH_n, its harmonic average tends to one. Outside the oversized cuts it is bounded above by a_0 log 2, and the oversized cuts have harmonic-averaged z_n tending to zero. Thus the log fraction of oversized cuts has limsup at most 1−1/(a_0 log 2). Taking a_0 down to 1/log 2 shows that n times the selected width exceeds 1/log 2+ε only on a log-null set for every ε>0. Together with z_n's limiting mean, the vanishing contribution on oversized cuts, and z_n≤nℓ_n log 2, this forces z_n→1 in logarithmic probability. It then forces both nℓ_n→1/log 2 and the binary split entropy to tend to log 2 in the same sense. This is for the worst-prior information criterion, without assuming cubic optimality.
