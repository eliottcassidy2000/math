# The odd-prime scalar probe cost is a Paley resolving invariant

December 10, 2026. This takes the [exact dyadic query problem](dyadic_scalar_exact_adaptive_nonadaptive_probe_cost_20261210.md) to \(Q=p^J\) for odd primes. Let \(w\) be the single unknown residue, \(S=X^2+YZ\), and query exact complex values \(\phi_Q(P(w))=\mathbb E e_Q(P(w)S)\). Let \(r_p\) be the least size of \(A\subset\mathbb F_p\) for which \(z\mapsto(\chi_p(z-a))_{a\in A}\) is injective, retaining \(\chi_p(0)=0\). This is the metric dimension of a Paley graph for \(p\equiv1\bmod4\), and the corresponding zero-and-orientation resolving number of the Paley tournament for \(p\equiv3\bmod4\); compare [Bailey–Cameron](https://webspace.maths.qmul.ac.uk/p.j.cameron/preprints/bsod.pdf#page=22) for the graph invariant.

Then the optimal predetermined affine cost is exactly
\[
 p^{J-1}r_p .
\]
The adaptive affine cost is between \(J\) and \(r_pJ\); at \(p=3\), where \(r_3=1\), the exact adaptive cost is \(J\) and the predetermined cost is \(3^{J-1}\). For arbitrary integral-coefficient polynomials and \(J\ge2\), the predetermined cost is between \(p^{J-2}r_p\) and \((p^{J-2}+1)r_p\).

## Local phase and terminal blocks

At a unit argument \(a\) of effective conductor \(p^k\), the \(YZ\) term contributes \(p^{-k}\), and the normalized quadratic Gauss sum contributes magnitude \(p^{-k/2}\), with phase constant for even \(k\) and a fixed unit times \(\chi_p(a)\) for odd \(k\). This follows from the recurrence \(G_k=p G_{k-2}\) (sum first over the top digit to force \(x\equiv0\bmod p\)) and \(G_1(a)=\chi_p(a)G_1(1)\). The latter has magnitude \(\sqrt p\) by the two-variable difference formula, since \(2\) is invertible. At conductor 1 the value is 1. Thus conductor is identifiable from magnitude, and at conductor \(p\) the coefficient decodes exactly the three signed/zero labels.

A terminal block consists of the \(p\) lifts of one site mod \(p^{J-1}\). An affine probe with nonunit slope is constant on every such block; a unit-slope probe is constant on all blocks except the unique one containing its root. Indeed away from that root block neither valuation nor stripped first digit can change. Inside the root block, its vector is exactly one translate of \(\chi_p\), possibly with a common sign reversal. Therefore at least \(r_p\) probes must be assigned to each block. The construction takes those translates in each block: conductor \(1\) or \(p\) singles out the correct block and the within-block replies identify the lift.

Adaptively, apply the digit-level resolving set after subtraction of the already known low digits: repeated zooming costs at most \(r_pJ\), with every probe still integral affine at modulus \(Q\). For the lower bound, an adversary maintains a complete prefix class and substitutes \(w=a+p^r z\) into the chosen affine coefficient. Remove the common \(p\)-valuation of its two coefficients; at some \(z_0\bmod p\) the resulting affine coefficient is a nonzero unit. The response on that entire subclass is constant by the phase formula. Each answer can leave a full class losing only one digit, so fewer than \(J\) probes cannot always finish.

## Arbitrary integral degree

A terminal block is visible only if \(P(a)=0\bmod p^{J-1}\) and \(P'(a)\) is a unit, since \(P(a+p^{J-1}z)\equiv P(a)+p^{J-1}zP'(a)\bmod Q\). Each such block needs \(r_p\) hit rows, and there are at most \(p\) visible blocks per row, by simple-root lifting from mod \(p\). This proves the lower bound even at unbounded degree.

For the upper bound, arrange terminal blocks into \(p^{J-2}\) groups indexed by \(h\bmod p^{J-2}\), with block centers \(r+ph\) for \(0\le r<p\). Within group \(h\) use one splitting polynomial per \(b\in A\),
\[
 P_{h,b}(w)=\prod_{r=0}^{p-1}(w-r-ph-p^{J-1}b).
\]
Each row has unit derivative at its roots, congruent to \(-1\bmod p\) because the root sites exhaust \(\mathbb F_p\). Conductor identifies the group; its rows give the top digit by the resolving set, with the common derivative sign known. At most \(r_p\) extra affine probes at conductor \(p\) read the initial digit \(r\), thus identifying the block exactly.

## The finite graph invariant

The simple bounds \(p-r_p\le2^{r_p}\) and \(r_p\le\lfloor2\log_2 p\rfloor\) also work in the tournament case. The first counts labels not themselves queried; for the second, a uniformly random anchor fails to separate two distinct labels with probability \((p-3)/(2p)\). The exact count follows from the quadratic correlation \(\sum_a\chi_p(x-a)\chi_p(y-a)=-1\), for example by mapping \(a\ne y\) to \((x-a)/(y-a)\), which ranges over all elements except 1. A union bound over the pairs gives the result. Exhaustive anchored subset search gives \(r_p=1,2,3,3,4,4,5,5,6,5,5\) for \(p=3,5,7,11,13,17,19,23,29,31,37\), respectively; translation symmetry justifies anchoring the first chosen site at zero. These are query counts on the single-weight model, not estimates for sampling a Fourier coefficient from noisy data.
