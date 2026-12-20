# Aligned tangent tails have only even relative powers

The [fourth-order tangent calculation](https://github.com/eliottcassidy2000/math/blob/fcbf14e837b2e9c3244f4c852000d85b66a8a936/research/gilbreath-tangent-kernel-skew-and-fourth-order-tail.md) shows no term of order k^(−p−3). In the same local smooth tangent-cell model, **every odd relative power vanishes**, not just the first. At the tangent total D=sk, the signed tail has a full asymptotic expansion supported on k^(−p−2), k^(−p−4), k^(−p−6), … . This is a parity property of the Gaussian atlas, not an assertion about prime gaps.

## The switch itself respects a reflected expansion

Assume the tangent gap J(x)=Mx−Δ(x) is smooth near s, with J(s)=J′(s)=0 and J″(s)>0. In the large tangent cell put n=k+1/2, t=1/n, and w=U/s−n. The two candidate cell defects (the active counts are k and k+1) extend smoothly to signed t by

    F_±(w,t) = (1±t/2)/t · J(s(1+wt)/(1±t/2)).

The apparent singularity is removable, since J has a double zero. Both branches vanish at t=0, and F_−(w,t)−F_+(w,t) divided by t has leading term 2αw, where α=s²J″(s)/2. The local switch is therefore a unique smooth w=c(t) near zero by the implicit function theorem, and the active order is F_− below the switch and F_+ above it when t>0.

Now F_−(−w,−t)=−F_+(w,t) and the same holds with the signs exchanged. Thus c(−t)=−c(t). For negative t define the *extension* H by the same branch order across c(t), not by taking the lower of F_± there. The extension satisfies H(−w,−t)=−H(w,t). This qualification matters: a naive minimum on the negative side would flip the branch order and defeat the argument.

For every nonnegative integer j, the moment ∫_(−1/2)^(1/2) w^j H(w,t) dw is a smooth function of signed t (split at c(t)), and has parity (−1)^(j+1) in t. In particular the mass has only odd powers of 1/n and the centered first moment only even powers, to arbitrary Taylor order. For a quadratic tangent gap, the explicit switch c(t)=−t/[4(1+√(1−t²/4))] illustrates the exact oddness.

## Weighted integral and midpoint sum

For p>0, the [cell Peano identity](https://github.com/eliottcassidy2000/math/blob/3b8cdabf989cd062e9639dc2a43e7705d7759f6e/research/euler-gilbreath-tangent-peano-kernel.md) gives a cell contribution proportional to

    n^(−p−2) ∫ (1+wt)^(−p−2) H(w,t) dw.

The weight inside the integral is invariant under (w,t)→(−w,−t). The entire smooth integral is therefore odd in t. The cell expansion is supported on n^(−p−3−2j) for j≥0, with a uniform remainder at any fixed order. Sum over the midpoints n=k+1/2,k+3/2,…. For every q>1 the midpoint sum of n^(−q) has expansion k^(1−q)/(q−1) plus only terms k^(1−q−2i), since Euler–Maclaurin at offset 1/2 has zero odd Bernoulli polynomials. Taylor and midpoint remainders can be taken to arbitrary fixed order and summed absolutely. This proves the all-order claim, in particular the absence of k^(−p−5) as well as the previously known k^(−p−3). Unaligned cutoffs do not possess this midpoint symmetry; they can retain phase corrections.
