# Two prime scales give a partial rank theorem on even strides

[Lagrange's lane-span theorem](https://github.com/eliottcassidy2000/math/blob/36118e6b306c061b2bc1b813c5925b95364edf23/research/lagrange-prime-lane-two-scale-full-span.md) assumes the stride is coprime to the field characteristic. The same monochromatic-prime-string input still excludes a precise family of linear locks on a stride divisible by p.

Use Lagrange's notation: characteristic p, B a power of p, an F_p-valued coloring of consecutive primes with two distinct colors on two reduced classes of a fixed modulus, and X_r(i;N) the pooled residue lanes. Factor the rank stride as m=h m_0 with h=p^a, gcd(p,m_0)=1. Fix one phase modulo m. For m_0>1 put t=ord_(m_0)(p); otherwise put t=1. Take widths n,p^t n, with n a power of p and n≥max(h,pB). Then the recurrent pooled vectors on this marked phase span dimension at least floor(B/h). For the quotient by common constants, n≥max(h,B) suffices and the bound is floor((B−1)/h). Both conclusions are unchanged if affine spans are used. For example, at B=8 with binary stride six, the two widths 8 and 32 guarantee **at least three independent quotient words** recurring on each marked phase, as well as zero. This does not assert full rank or occurrence of a specified nonzero word.

## Which local tests survive the missed rank classes?

Take a linear functional with nonzero mask M(S)=D^v Q(S), D=S−1, Q(1)≠0, e=B−v. **If h divides e, it cannot lock to zero eventually at both widths on the marked phase.** The pooled test is (S^N−1)Y, where choose Y with D^eY=Q(S)b, exactly as in Lagrange's construction. Hence a lock would make Y eventually periodic with period T=(p^t−1)n on the phase translated by n, and m divides T.

On a long constant-color block of b, after trimming a bounded fringe, Q(S)b is constant, and Y is periodic there with power-of-p period P, the least such power at least e+1. These facts follow from D^(e+1)Y=0 there and D^P=S^P−1. We have P|n by the width hypotheses, including e≤B−1 for masks in the quotient. Because e≥h, the sampled translated phase sees precisely one class modulo h within each P-period. For any residue modulo P in that class, choose a compatible representative modulo T lying on the named phase, by CRT; within a sufficiently long late block we can read it. Eventual T-periodicity forces the same P-signature **on this one class** in every sufficiently long late block.

Unlike a general difference operator D^e, when h|e its exact identity
\[
D^e=(S^h-1)^{e/h}
\]
reads only entries in that class. Thus Q(S)b has the same constant value in all such blocks, contradicting [Shiu's two colors of consecutive-prime strings](https://doi.org/10.1112/S0024610799007863).

## Convert excluded pivots to span

In the coordinate basis 1,D,…,D^(B−1), a nonzero mask has first nonzero position v. The annihilator of the late recurrent span has a row-echelon basis, so its dimension is at most the number of positions where a first nonzero entry is allowed. The test above excludes every position B−e with e a positive multiple of h, giving the claimed codimension. In the quotient omit position v=0 from the dual space before counting. The zero vector or zero coset recurs on long monochromatic blocks as in Lagrange's proof. When h=1 this recovers his full-rank result. The [curried Pascal horizon atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/curried-pascal-zero-defect-horizon.md) suggests keeping derivatives by their filtration position: here the missed phases remove some pivot tests but do not erase all of them.
