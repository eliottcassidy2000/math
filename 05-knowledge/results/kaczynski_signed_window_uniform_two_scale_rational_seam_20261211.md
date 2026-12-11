# A uniform two-scale law at every higher rational signed-window seam

Take a word (0,ldots,F) with the two endpoint pins 1 and 0 and independent Bernoulli(p) interior. As in the [finite fringe model](lagrange_signed_window_finite_fringe_collision_seam_20261211.md), (E_k) is the event that all chains of step (F-k) are weakly monotone in the direction required by the pins. Continue Euler's exact chain computation and the [inner-seam law](lagrange_signed_window_rational_rung_inner_seam_20261211.md) to the entire (1/p) neighborhood on the lower side. No boundedness assumption on (p^2F) is needed.

**Theorem.** Let (p	o0, pF	oinfty), fix an integer (jge3), set (t=F(1-1/j), b=lceil tceil), and take an integer (mle b) with (p(b-m)) bounded. Put (r=p(1-p)), (W_e=sum_{i=0}^{e+1}p^i(1-p)^{e+1-i}), (R_e=W_e^e/W_{e-1}^{e+1}), and
[
 A=r^{j-1} W_{j-1}^{F/j-1}/W_{j-2},qquad
 D=sum_{mle k<t} R_{j-1}^{k-t}.
]
The probabilities of at least one hit below and above (t), respectively, are asymptotic to (AD) and (A); a zero lower sum means there are no lower candidates. The probability both occur is (o(A)) and, if (D>0), also (o(AD)). The probability of any hit is ((1+o(1))A(1+D)).

Conditionally on a hit on either chosen side the hit is unique with probability (1-o(1)). The lower conditional law is within (o(1)) total variation of the probability masses (R_{j-1}^{k-t}/D). The upper conditional law is within (o(1)) of a shifted geometric law of ratio (R_j), started at the first integer strictly above (t); in particular (p(k-t)Rightarrow mathrm{Exp}(1)). These conditional laws also hold given that there is no hit on the other side.

Consequences: at fixed (b-m=B), (D	o B). If (b-m	oinfty) but (p(b-m)	o0), then (Dsim b-m). If (p(b-m)	o a>0), the upper conditional branch still survives with relative probability
[
 Pr(	ext{upper hit}mid	ext{any hit from }m)simrac{p}{e^a-1}.
]
On the lower branch (p(k-m)) has limiting density (e^{-x}/(1-e^{-a})) on ((0,a)). That exponential denominator cannot be recovered by extending the uniform inner-seam law.

## Proof

For (N=F-k), (F=eN+s), (0<s<N), the two distinct pinned chains each have (e) edges; all the other chains independently have admissible mass (W_e) or (W_{e-1}). Hence (P(E_k)=r^e W_e^{s-1} W_{e-1}^{N-s-1}). At (s=0) the incompatible pins share a chain and the event is impossible. Each band is geometric with ratio (R_e). The interpolated mass immediately to the left of (t) is (A), and between the two formulas the jump is (J_j=rW_{j-2}/W_j). For fixed (j), (J_j=p+O_j(p^2)) and (R_j=1-p+O_j(p^2)). Thus the left sum is exactly (AD), and the sum from the first integer strictly exceeding (t) to the next seam is asymptotic to (A J_j/(1-R_j)sim A).

For the range beyond the first right band, (W_e) is log-concave (write it as ((1-p)^{e+1}(1-x^{e+2})/(1-x)), where (x=p/(1-p)<1)). Therefore (R_ele1-r), and every further seam decreases the interpolation, by (r W_{e-2}/W_ele p/(1-p)) since (W_ege(1-p)^2 W_{e-2}). Integer divisibility sites only delete mass. We can truncate the upper sites at (t+H) with (1/pll Hll F) and (p^2H	o0), with discarded mass (o(A)); for example use the integer part of the smaller of (sqrt{F/p}) and (p^{-3/2}). For mixed-pair probability the discarded mass is also (o(AD)) when (D>0), as (Dge1).

Now condition on one hit with shift (N), and let (N') be a different shift in the retained interval. For the second hit, the first (j-1) noninitial locations in its pinned-one chain must all be 1. They are in pairwise distinct nonzero classes modulo (N): the residue differences are bounded integer multiples of (N'-N=o(F)) and (Nasymp F). If a forced-zero chain is encountered the conditional probability vanishes. Otherwise each such bit has conditional probability (O_j(p)) of being 1 in its own free chain, as chain lengths are bounded and the all-zero word alone has probability (1-O_j(p)). Independence across chains gives (P(E_{k'}mid E_k)=O_j(p^{j-1})), in either order. There are (O(H+1/p)) sites, so the conditional sum is (o(1)) uniformly. Applying this bound separately to each side gives relative isolation and the relative mixed bounds; it also shows total variation from the normalized first moment on the corresponding side. The limiting densities follow from (log R_{j-1},log R_j=-p+O_j(p^2)). The (j=2) mesoscopic lower branch is not covered: there one fresh pin does not by itself imply vanishing conditional multiplicity, and a cluster law is needed.
