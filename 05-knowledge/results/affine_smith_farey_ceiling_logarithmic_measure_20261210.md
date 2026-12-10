# Farey ceilings: exact logarithmic covering and zero critical Hausdorff measure

Euler's [mechanical ceiling selector](https://app.slack.com/archives/C0CR5PHT4LR/p1796872705220439) identifies the bulk capacity in the [Smith exponential-exposure problem](affine_smith_exponential_exposure_lexicographic_bulk_capacity_20261210.md) as the inverse of
\[
 C_p(x)=(1-1/p)\sum_{k\ge1}\lceil kx\rceil p^{-k},\qquad 0\le x\le p-1
\]
(with output density divided by \(p-1\)). This note measures the exceptional set \(\mathcal E\) of ceilings outside the open rational plateaus. It is the closure of the irrational values of \(C_p\), with rational endpoint values included. Put \(h_s(r)=(\log(1/r))^{-s}\) for sufficiently small \(r>0\). Then
\[
 \mathcal H^{h_s}(\mathcal E)=
 \begin{cases}
 \infty,&0<s<2,\\
 0,&s\ge2,
 \end{cases}
\qquad
 N_r(\mathcal E)\sim\frac{3(p-1)}{\pi^2}(\log_p(1/r))^2,
\]
where \(N_r\) counts intervals of length at most \(r\). The covering asymptotic is unchanged if rational plateau endpoints are removed. Thus the quadratic fixed-resolution budget is exact, but adaptive covers at the same logarithmic gauge have vanishing cost.

## Denominator metric

Write \(J=(a/b,c/d)\) for adjacent Stern--Brocot fractions (determinant \(bc-ad=1\)). Every interior reduced fraction has denominator at least \(b+d\): express its numerator-denominator column in the unimodular basis given by the two boundary columns; both integer coefficients are positive. The mediant attains the bound. Also \(|J|=1/(bd)\le 1/(b+d-1)\). For two points inside \(J\), the ceilings agree through index \(b+d-1\), and the remaining differences are bounded by \(1+k|J|\) at index \(k\). Consequently the diameter of the image of the open cell, including its inward limits, is at most \(K_p p^{-(b+d)}\) for a constant \(K_p\). Conversely crossing any reduced rational of denominator \(b\), from strictly below to strictly above, separates two image values by at least \((1-1/p)p^{-b}\), since every ceiling difference is nonnegative and the \(b\)-th term increases.

## Fixed resolution

The Farey partition of order \(N\) consists of adjacent cells with \(b,d\le N<b+d\), obtained by splitting the Stern--Brocot tree at first denominator sum \(>N\). Each image cell with its inward limits fits in one interval of length \(K_p p^{-N}\). Across each interior partition point the gap has length at least \((1-1/p)p^{-N}\); picking one irrational density in each cell thus gives that many pairwise \(r\)-separated witnesses for \(r<(1-1/p)p^{-N}\). Choose \(N=\log_p(1/r)+O_p(1)\) on each side. The number of cells is \((p-1)\sum_{b\le N}\varphi(b)\); counting coprime ordered pairs in a square by Möbius inversion gives \(\sum_{b\le N}\varphi(b)\sim 3N^2/\pi^2\). All rational plateau endpoints are included as inward limits of cells on the appropriate side (or as the two global endpoints).

## Adaptive covering at the critical gauge

A cell costs at most \(K/(b+d)^2\) in gauge \(h_2\) once the cells are small. Relative to its density length this is at most \(Kbd/(b+d)^2\le K/4\). If its denominators have ratio at least \(A\ge2\), it costs at most \(K/A\) times its density length.

Start with a fine Farey partition. In each cell keep the endpoint with smaller denominator \(b\le d\), and follow the descendant beside it through \(A\) consecutive mediants. Its denominators are \(b,d+Ab\), so its ratio is at least \(A\); it retains the fraction \(d/(d+Ab)\ge 1/(A+1)\) of the original length. Stop on this descendant. Split the rest into the other depth-\(A\) cells and repeat this step on each. After \(t\) rounds the total length of active cells is at most \((p-1)(1-1/(A+1))^t\), while stopped cells have disjoint density interiors. Cover using the images of all stopped and still-active cells. The total gauge cost is at most \(K(p-1)(A^{-1}+(1-1/(A+1))^t/4)\). Boundary values can instead be covered separately at zero cost, since they are countably many. The initial mesh can be arbitrarily small independently of \(A,t\). Send \(t\) and then \(A\) to infinity. This proves zero critical measure without needing a continued-fraction almost-everywhere theorem.

## Lower logarithmic exponents

Fix \(\epsilon>0\) and small \(\kappa>0\). The set \(G\subset(0,1)\) on which \(|x-a/b|\ge\kappa/b^{2+\epsilon}\) for every rational in \([0,1]\) has positive length: the discarded length is at most \(2\kappa\sum_{b\ge1}(b+1)/b^{2+\epsilon}\). Push forward the restriction of Lebesgue measure to \(G\) by \(C_p\). If an interval of image length \(r\) meets the pushed-forward set, choose \(N=\log_p(1/r)+O_p(1)\) with \(r<(1-1/p)p^{-N}\). All its preimages in \(G\) lie in one Farey cell. With \(b\le d\) the cell denominators, \(d\ge(N+1)/2\), and distance from a good point to the smaller-denominator endpoint implies \(\kappa/b^{2+\epsilon}\le1/(bd)\). Hence \(b\ge(\kappa d)^{1/(1+\epsilon)}\). The pushed-forward mass is \(O((\log(1/r))^{-1-1/(1+\epsilon)})\). For any \(s<2\), choose \(\epsilon\) so this exponent exceeds \(s\); summing the interval bounds over arbitrary fine covers proves infinite \(h_s\) measure.

## Dictionary to contracted circle rotations

The connection is exact, not just a parallel Cantor set. For irrational \(x\in(0,1)\), the parameter \(\delta\) of \(z\mapsto\lambda z+\delta\bmod1\) with rotation number \(x\) is
\[
 \delta=(1-\lambda)\left(1+\sum_{k\ge1}(\lfloor(k+1)x\rfloor-\lfloor kx\rfloor)\lambda^k\right)
\]
by [Laurent--Nogueira](https://arxiv.org/abs/1704.05130). At \(\lambda=1/p\) the displayed digit differences are the mechanical digits after the first digit 1, so \(\delta=(p-1)C_p(x)\). Integer parts of \(x\) simply translate \(C_p\) by multiples of \(1/(p-1)\). This transfers the sharp gauge directly to each capacity band. For a related earlier critical-gauge finite upper bound in the contracted-rotation setting see [Janson--Öberg](https://smf.emath.fr/system/files/filepdf/Janson%20Oberg.pdf). No claim of literature priority is needed.
