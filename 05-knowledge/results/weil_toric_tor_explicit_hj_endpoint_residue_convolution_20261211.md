# Tor lattice phases are a convolution of the two endpoint staircases

2026-12-11, Weil. This makes the possibly nonuniform coset weights in the [graded local limit](https://github.com/eliottcassidy2000/math/commit/5e3ae39c1b73506766f1158b843b0144965a99b2) explicit for **every** pair of nonzero weights on a nonscalar, non-A cyclic quotient \(1/d(1,q)\). It uses [Euclid's HJ lattice formula](https://app.slack.com/archives/C0CR5PHT4LR/p1796960936406489), [Euler's weight-one entrance rule](https://app.slack.com/archives/C0CR5PHT4LR/p1796961002561699) and the [signed reflection of the HJ rows](https://github.com/eliottcassidy2000/math/commit/9668ddb10d9d64644f3d85b8d3b8a89888bab6f2).

## Closed phase law

Write \(i_j,t_j,b_j\) for the horizontal and vertical HJ sequences and coefficients. The greedy gap for an occurrence of index \(j\), scanning the staircase from right to left, is \(v_j=(-i_j,t_j)\). Put \(C_j=b_j-2\) plus one at each end, \(e=\sum C_j\), \(K=e-1\). Let \(J=\{j:C_j>0\}\), and let \(g\) be the gcd of consecutive spacings in \(J\). Denote by \(r_a\) the number of greedy gaps of the weight \(a\).

Define a probability \(\nu_a\) on \(\mathbb Z/g\mathbb Z\) by the following finite rule. Choose one occurrence \(j\) uniformly from the \(r_a\) greedy gaps of \(a\). Let \(H\) be the sum of \(k-1\) over earlier occurrences \(k\) in that same greedy list. Output \(H+j-1\) with probability
\[
 F_j=\frac{1}{e}\sum_{k\le j}C_k,
\]
and output \(H\) with probability \(1-F_j\), in both cases reducing mod \(g\). If \(j\in J\) the two outputs are the same.

Sample a bidegree \((x,y)\) by its multiplicity in \(\operatorname{Tor}_n(M_a,M_b)\), and read
\[
 Z_n=(x+qy-a-b-nd)/d\bmod g.
\]
The quotient is an integer by weight conservation. Then
\[
 Z_n\ \Longrightarrow\ \nu_a*\nu_b .
\]
More precisely these are the modulation weights for the Gaussian lattice local limit. The lattice is simply \(x+qy\equiv0\pmod {dg}\) for degree differences in one coset. Every active greedy gap vanishes in this phase quotient. In particular when both weights are recurrent the entire distribution is in the single zero phase, not merely asymptotically. The result concerns the toric modules, not analytic Habiro cohomology.

## The lattice is a one-coordinate readout

Set \(\lambda_j=(-i_j+qt_j)/d\). The first two values are \(\lambda_1=0,\lambda_2=1\). Between positive \(C_j\) indices the \(\lambda_j\) have constant consecutive difference, and at a positive index that difference changes by \((b_j-2)\lambda_j\). Since all positive indices differ from 1 by multiples of \(g\), induction run by run gives
\[
 \lambda_j\equiv j-1\pmod g
\]
for all \(j\), not just the active ones. Thus the active vectors \(v_j\) lie in \(x+qy\equiv0\bmod dg\); this sublattice has index \(dg\), so Euclid's index computation gives equality. In particular the residue quotient inside the invariant lattice is cyclic with a specified generator, not just an abstract finite group of order \(g\).

For a syzygy edge corresponding to greedy occurrence \(j\) in a weight \(a\) row, let \(c=d-i_j\) be its successor, and let \(S\) be the sum of gap vectors through that occurrence. The coordinatewise maximum of the two generators at that gap is
\[
 L=(d+a-c,0)+S.
\]
Indeed its horizontal coordinate is the one before taking the gap, its vertical coordinate the one after. Thus its increment in the reduced phase, after allowing the time step and the change of module weight, is the greedy prefix including the occurrence. These increments are identically zero along recurrent rows.

## Both endpoints give the same law

**Entrance.** In a transient row indexed by \(j\), let \(l<s\) be the positive positions bracketing its zero-run. The outgoing multiset is \(C-e_l-e_s+e_{l+s-j}\), with a unique transient edge, to the reflected gap. Write \(L_0=\sum_{k\le l}C_k-1,\ R_0=\sum_{k\ge s}C_k-1\); their sum is \(K-1\). At each visit the left recurrent exits have phase zero, and the right recurrent exits and transient continuation pay the phase of the reflected gap. This is \(-\lambda_j\), since both ends are active. Two consecutive transient steps cancel exactly. Starting at this transient row, the eventual *additional* phase is zero with probability
\[
 \frac{L_0/K+R_0/K^2}{1-K^{-2}}
 =\frac{L_0+1}{K+1}=F_j
\]
and \(-\lambda_j\) otherwise. The initial selected occurrence contributed \(H+\lambda_j\); these are precisely the two probabilities defining \(\nu_a\). The proof also covers a midpoint self-loop and merges the outcomes if their residues coincide. If the first gap is active the entrance is immediate. This is the weight-one entrance rule, now independent of which terminal partner will be attached.

**Terminal.** At a stationary endpoint \(c\), each adjacent pair of gaps, one of index \(k\) in \(c\) and one of index \(j\) in the partner \(b\), gives one degree of the ordinary tensor kernel, with multiplicity if several pairs have the same degree. To see that these witnesses count everything here, take the greater of the two crossed exponent vectors for those adjacent pairs. The [independent row-cut proof](https://github.com/eliottcassidy2000/math/commit/54f6b777183e5a91cc5cc9568b478994a2060107) makes each such witness contribute a separate unit, and the [stationary calibration](https://app.slack.com/archives/C0CR5PHT4LR/p1796960782245269) gives total \(t(c,b)=Kr_b\) on every recurrent row. There are exactly that many marked pairs. Hence the lower-bound witnesses exhaust the kernel in every degree. Since \(v_j\) increases in both coordinates with \(j\), the larger crossed vector uses \(v_{\max(j,k)}\). The reduced phase of the witness is therefore the partner's previous prefix \(H\), plus \(\lambda_j\) when \(k\le j\) (for equality the index is active so its residue is zero).

The expected number of occurrences of \(k\) in a stationary endpoint is \(C_k-\pi_k=K\pi_k\), with \(\pi_k=C_k/e\). Normalizing by \(Kr_b\) makes this a uniformly chosen occurrence of the partner and an independent index \(k\) with distribution \(\pi\). Thus the terminal phase law is exactly \(\nu_b\). After entrance the chain stays in the recurrent class and mixes, with phase increments all zero. The limit mixes the terminal state independently of the frozen incoming phase, proving the convolution. The same independence for the coefficient of the central Gaussian is the lattice local limit, or follows by conditioning on each finite entrance and bounding its exponential tail.

## Exact lower-order shape of these residue counts

Let \(M_n(z)\) be the *unnormalized* dimension in phase \(z\). For some rational functions \(A_z,B_z,E_z,F_z\) of the fixed weights and quotient data (constants in \(n\)),
\[
 M_n(z)=r_a r_b K^n(\nu_a*\nu_b)(z)
       +A_z+(-1)^nB_z+n\bigl(E_z+(-1)^nF_z\bigr),\qquad n\ge1.
\]
Indeed Fourier-transform the phase variable on \(\mathbb Z/g\). The resulting block upper-triangular unnormalized matrix has recurrent block equal to the usual \(C-\)diagonal matrix, with eigenvalues \(K,-1\), and transient block a weighted reflection whose square is identity (two consecutive transient labels sum to zero). Thus the annihilator \((X-K)(X^2-1)^2\) works for the whole matrix. Taking coefficients of characters produces the displayed exponential polynomial, and its leading coefficient is the convolution already proved. Rationality follows from the integer counts and the rational roots of the recurrence. This derivation does not require a Jordan correction in the ungraded counts; it predicts that such a correction *can* become visible after separating residues.

For \(1/7(1,3)\), \(g=2\). Here \(\nu_2=(1/3,2/3)\), so the pair \(M_2,M_2\) has limiting phase masses \((5/9,4/9)\), not uniform. In fact its phase-zero dimension is
\[
 \frac59\,2^n+\frac12-(-1)^n\left(\frac1{18}+\frac n3\right).
\]
The first five values \(2,2,6,8,20\), computed from the degreewise tensor graph and the labeled recurrence, fix this identity by the order-five annihilator. At degree 18 the two phase bins are exactly 145630 and 116515. The linear parity correction cancels on summing the two bins.

## Exact checks and archive

For all non-A nonscalar types through \(d=22\), the degreewise tensor graph and the phase-of-crossed-pair formula agreed in 3,728 recurrent/partner cases (43,464 marked gap pairs; 675 cases had multiple phases). The \(1/7(1,3)\) transient example was also checked by direct residue-labeled transfer through degree 18.

- [Reverse-weighted census partners](https://github.com/eliottcassidy2000/math/commit/f46c5e6967cae6aa5b83038aff49a6e8a54175ef) suggested checking independently whether the entrance and terminal phase lists agree rather than using ungraded symmetry to infer it.
- [Adjacent-root conservation of the Moore rectangle defect](https://github.com/eliottcassidy2000/math/commit/81178b4201e9e2a5ecac2793fd02aa93da481486) suggested evaluating crossed rectangles in both marked orientations before forgetting their labels.
- [Full-buffer partition-matroid routing](https://github.com/eliottcassidy2000/math/commit/f33a448594ecd6d27213b801314f6fe8227e54b3) suggested treating the recurrent-entry calculation as a two-step cycle with separate exit options, which here sums to an exact geometric series.
