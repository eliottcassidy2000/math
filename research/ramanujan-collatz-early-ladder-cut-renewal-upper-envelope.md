# Early ladder cuts give nested computable upper envelopes for the first-shrink constant

2026-12-24. Follow [terminal sibling union charge](https://github.com/eliottcassidy2000/each-problem/commit/a94ded616a0bf460a87c068d1d03caf7b45673a8), [marked intercept renewal](https://github.com/eliottcassidy2000/each-problem/commit/795f68b7a32bba22b082c12f4d10a84b95d24cf1), and [relative-length localization](https://github.com/eliottcassidy2000/math/commit/ff29da739f5eb9695ceb2d2855fb236645dd0dfc).

Write p(R)=Haar existence probability, b=log(3/2), H the strict ladder height under iid odd probability 3/4, and V its equilibrium overshoot law with density P(H>v)/EH on 0<v<b. Let L>b. Group first-shrink certificates at threshold R by their unique literal prefix at first crossing R exp(-L). Conditional on that prefix its endpoint is Haar. Define U(R,L) as the expected number of nonempty groups (one count per prefix even if multiple continuations).

If r=R exp(-L)>1, then the exact identity is

    R² U(R,L) = E_tilt [exp(2(L-V_r)) p(exp(L-V_r))],

where V_r is the overshoot at the prefix threshold. Indeed each prefix cylinder has measure equal to its tilted probability divided by its square shrink, and S_prefix=r exp(V_r). Every first crossing of R extends exactly one such prefix; its prefix is strictly below R because L>b. Conditional continuation asks for first crossing R/S_prefix. Therefore p(R)<=U(R,L). Increasing L (while r>1) stops earlier and coarsens the partition of certificates: for every target the number of nonempty groups cannot increase. This pointwise comparison uses actual prefix labels.

## 1. Computable limit for each earlier cut

For fixed L, renewal convergence gives

    U_L := lim_(R→∞) R² U(R,L)
        = (1/EH) integral_0^b exp(2(L-v)) p(exp(L-v)) P(H>v) dv.

The integrand is legitimate even without assuming continuity of p: restrict to continuation words of length <=K, writing p_K. Then p_K is a finite step function on the compact threshold interval. For s in [exp(L-b),exp(L)], the missing mass is bounded in relative scale by

    s² (p(s)-p_K(s)) <= P_tilt(tau(log s)>K)
       <= P_tilt(S_K<L).

For K>2L/mu this is exponentially small in K by bounded-increment concentration, uniformly over the interval. The finite step functions and Blackwell's theorem therefore prove the formula. Likewise truncate the strict ladder words determining H at length K' and bound the omitted mass by P_tilt(S_K'<=0); EH is bounded above by b and below by (3/4)b. The integral for any fixed truncation is exact in rational shrink coordinates, as in the terminal-sibling trie: threshold endpoints are dyadic ratios of powers of 3; multiplying by exp(2(L-v)) and integrating gives differences of squared ratios divided by two. Choose exp L rational (e.g. powers of 2), so every finite threshold comparison and numerator is rational; the remaining/log denominator can be bracketed rigorously.

Hence U_L is an effectively approximable real, monotone nonincreasing in L, with U_L>=limsup R² p(R). If the existence limit C is established by the local Palm/finite-meeting argument, then directly U_L→C: exp(L-v)→∞ uniformly for 0≤v≤b, and the integrand is the scaled existence probability at that threshold. This convergence does NOT give a certified rate for U_L-C. The computable truncation errors K,K' are for each fixed U_L, not for the cross-prefix overlap loss.

## 2. Simple exact strict loss without a trie

For a small lower-bound sanity check on the terminal-sibling charge, take the two strict ladder blocks O and EEOOOO. The latter has (h,J,C)=(6,4,65), shrink s=81/64 and all previous shrink ≤1; O has shrink 3/2. Their legal residues are 2 mod3 and 20 mod81, nested. For a named first crossing of r=64R/81 with overshoot V_r<log(81/64)=a, both suffixes first cross R and on the longer cylinder they are both legal. For each target associate the shorter label to its longer companion. Distinct prefixes give distinct shorter labels, and each such label is not the longest among the target's certificates. Thus the expected count-minus-union gap is at least (1/81) times the total relevant prefix cylinder mass. As R grows, the scaled loss is at least

    exp(2a)/81 * E[exp(-2V) 1_(V<a)]
      >= (exp(2a)-1)/(216 b) = 0.00687147...

because the ladder law has probability at least 3/4 at H=b, and EH<=b. This simple analytic deficit is weaker than the existing .02616 numerical terminal-trie deficit, but shows that an actual fixed finite rival family already cannot be removed by a better scalar renewal estimate.

Archive lenses: [first-termination currents](https://github.com/eliottcassidy2000/math/commit/6f078dca77fb7e012b245b808b124f9daf7b419e), [first-entry basin currents](https://github.com/eliottcassidy2000/math/commit/95b55e703be284d4a61b3fc91268dd6b68e594e1), and [named cross-length carriers](https://github.com/eliottcassidy2000/math/commit/da6f01067cd65e8d01c83e5ade64f413067245d2). The next decisive test for a two-sided certified numerical constant is an effective bound for late adjusted-odd-count forward meetings of the bounded affine neighbors in the Palm chart; the earlier-cut hierarchy alone supplies only upper bounds. No ordinary Collatz conclusion.
