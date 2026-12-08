# Erdős 50: largest-prime stars, balanced windows, and the 3/4 Fermat test

**Status:** PROVED bounds/reductions; FINITE-EXACT modular arithmetic and prime tests. Erdős 50 remains OPEN. December 7, 2026.

## A sample across otherwise unrelated sessions

The [aliquot fiber study, October 28](../session83_aliquot_divisor_grammar_20261028/SOURCE_DENSITY_AND_FIBER_WEIGHTS.md) warns that source density and density after grouping by target are different measures. Here the exact reciprocal weights must travel with the fibers. The [August Stern–Brocot divisor stars](../../../01-canon/theorems/THM-4059-stern-brocot-depth-packet-character-and-divisor-star-convolution.md) motivate deleting one marked vertex and keeping the common core, rather than treating every completion as independent. The [July Ramanujan truncation second moment](../../../01-canon/theorems/THM-877-ramanujan-truncation-second-moment.md) warns that a log loss can be intrinsic to the whole packet. [November's middle-out tournament host](../chanpak_midpoint_ogg_chambers_20261118/README.md) motivates matching the two sides around the true center with their boundary conditions intact. The [August cross-resultant conductor](../../../01-canon/theorems/THM-3038-split-monogenic-order-cross-resultant-conductor-and-affine-owner-boundary.md) suggests keeping the integer defect after the rational projection. The [December golden-character Möbius window](../paley21_quintic_ports_20261203/MOBIUS.md) is a nearby caution: a valid reduction to a narrow grouped window is not an estimate inside the window.

These are sources of mechanisms, not claimed equivalences among problems. Here is what transfers.

## 1. A whole one-prime star is too light

Fix a rational \(x=A/B\in(0,1)\) that is not a finite Euler-product address, such as \(3/4\). The finite head cutoff is the one from the [weighted tangent reduction](README.md), \(y=\log L/(hL)\), \(L=\log(1/h)\). Its prefactor \(M_y=\prod_{p\le y}(1-1/p)\asymp1/L\), with \(hy\to0\). For a fixed selected core \(C\), write
\[
P_C=\prod_{p\in C}p,\qquad R_C=\prod_{p\in C}(p-1),\qquad v_C=R_C/P_C.
\]
The **star** consists of adding one selected prime \(p\le y\), \(p>\max C\), with \(\max\varnothing=1\). This partitions all nonempty addresses without overcounting. The completions have ratio \(v_C(1-1/p)\) and each weight is \(M_y/[R_C(p-1)]\).

**Proposition.** Uniformly over cores, the weight of one whole star inside \([x-h,x+h]\) is \(O_x(h/L)\). For any fixed \(\epsilon>0\), the part of a star whose final prime is at least \(h^{-1/2-\epsilon}\) has weight \(O_{x,\epsilon}(h/L^2)\).

**Proof.** If one completion hits, then \(v_C>x\), since \(v_C/p\gg_x1/y\gg h\). Put \(p_0=v_C/(v_C-x)\). Every hitting prime satisfies \(p=p_0(1+O_x(hp_0))\) and lies in an interval of length \(O_x(hp_0^2)\), with \(p_0=O_x(y)\). Since \(v_C\ne x\) is rational of denominator dividing \(P_C\), its gap from \(x\) is at least \(1/(BP_C)\), giving \(P_C\gg_x p_0\) and \(R_C\gg_x p_0\). If \(hp_0^2\ge1\), the elementary bound \(O_x(hp_0^2)\) on the number of integers in the interval gives total weight \(O_x(h/L)\). If \(hp_0^2<1\), there are only \(O_x(1)\) completions; each completed rational address is itself at least the reciprocal of \(B\) times its product denominator away from \(x\). Thus each has weight \(O_x(h/L)\) by the rational single-atom bound. For the late primes \(p_0\gg_x h^{-1/2-\epsilon}\), the containing interval can be taken of length a fixed positive constant times \(hp_0^2\), with log length \(\gg_\epsilon L\). Brun–Titchmarsh at modulus 1 gives \(O_{x,\epsilon}(hp_0^2/L)\) primes. This yields the second bound. [Montgomery–Vaughan large sieve](https://www.cambridge.org/core/journals/mathematika/article/abs/large-sieve/2B0269C6D6662EED351C6C06AA8D62ED).

If the finite head has mass \(\gg h\) in a window, it needs \(\gg L\) **distinct cores**, not just \(\gg L\) addresses. If that much mass comes from the late band, it needs \(\gg L^2\) distinct cores there. This is an occupancy requirement, not a contradiction.

## 2. Exact two-sided transport to prime counts

A core that hits has center \(p_0\) as above. Its left and right windows for the prime variable are
\[
J_-=\left[\frac{v_C}{v_C-x+h},p_0\right),\qquad
J_+=\left[p_0,\frac{v_C}{v_C-x-h}\right].
\]
Both must be clipped to \((\max C,y]\). The endpoint \(p_0\) is not an eligible prime because \(x\) is a non-anchor. Before clipping these two lengths differ by a relative \(O_x(hy)\), but clipping can make their available prime counts very different.

Let \(n_\pm(C)\) count the primes in the clipped windows. Under a finite upper local slope at \(x\) which bounds the normalized finite head masses (in particular under a finite derivative, by the transport lemma in the [main note](README.md)), the two normalized masses are, up to \(o(1)\),
\[
\frac{M_y}{h}\sum_C \frac{n_\pm(C)}{R_C(p_0-1)}.
\]
Indeed, on the two clipped windows \(1/(p-1)=(1+O_x(hy))/(p_0-1)\) uniformly whenever \(p_0\) is bounded away from 1, as it is here: \(v_C\le1\) gives \(p_0\ge1/(1-x)>1\). Multiplying the relative error by total local head mass \(O(h)\) proves the claim. A finite positive derivative would force the same positive limit on both sums. Thus the problem really is a **weighted sum of prime-count differences in moving, usually distinct windows**, with exact start and termination guards. Replacing each window by an unconditional average prime density does not yet justify summing these weights.

## 3. The unexpected Fermat chain at 3/4

Keep the integer defect \(D=4R-3P\) of a positive rational address \(R/P\). Appending \(p\) changes it by the exact recurrence
\[
D' = pD-4R=(p-1)D-3P.
\]
If \(D=1\), the unique next integer preserving \(D=1\) is \(p=4R+1\). Starting with \(p=5\), the resulting all-prime chain is literally the known Fermat ladder \(5,17,257,65537\). Its last core is
\[
(P,R)=(1431655765,1073741824),\qquad 4R-3P=1.
\]
The required successor is \(2^{32}+1\), composite. More generally, among all selected sets with \(R\) a power of two, the nonempty solutions \(4R-3P=1\) are exactly the initial all-prime Fermat prefixes starting with 5. Proof: each selected prime must have power-of-two predecessor, hence be Fermat; \(2,3\) cannot be selected since they force ratio below \(3/4\). If the largest selected Fermat index is \(m\) and \(R=2^s\), the order of 2 modulo that prime is \(2^{m+1}\) and divides \(s+2\), because the prime divides \(2^{s+2}-1=3P\). But \(s+2\le2^{m+1}\), with equality only when every index \(1,\dots,m\) was selected. The converse follows by telescoping the Fermat product. This does not classify addresses with \(R\) having odd factors.

The closest prime completions on either side of the center \(p_0=2^{32}\) are \(4294967291\) and \(4294967311\), verified by trial division through the square root for the endpoints and testing all intervening integers. The defects become \(-5,+15\) respectively. The individual weights are in ratio \(4294967310/4294967290\), almost one, but the distances from \(3/4\) are in ratio almost three. This is a literal example of comparable weights without reflected geometry, from a single common core. It is not a derivative counterexample; Section 1 bounds this entire star.

## 4. Two-prime completion has an exact factorization

For a core \(R/P\) and general target \(A/B\), put \(d=BR-AP\). With two new primes \(p,q\), keep the exact defect \(D=BR(p-1)(q-1)-APpq\). Then
\[
(dp-BR)(dq-BR)=ABRP+dD.
\]
For any specified \(D\), divisors of the right side, the congruences of both factors to \(-BR\bmod d\), prime tests, and the scale constraints recover the two-coordinate completions. Here \(d\ne0\) at a non-anchor. In a ratio window the admissible \(D\)'s satisfy the exact integer inequality \(|D|\le BhPpq\). This is a middle-out two-prime decoder. A divisor bound at each fixed defect alone cannot handle the whole moving window; the remaining estimate must retain correlations across defects and cores.

**Next decisive test.** Balance the weighted clipped prime intervals for a fixed rational target (the Fermat branch supplies a hostile single-core model), or find a quantitative concentration of enough distinct cores on one side to exclude a positive flat tangent. Neither the star bounds nor the two-prime factorization proves that step.
