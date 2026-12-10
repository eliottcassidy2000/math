# One extra integral direction is forced in the first dyadic cyclic Artin test

December 10, 2026. Closes the cyclic case left out by the [Frattini-layer rank theorem](https://github.com/eliottcassidy2000/math/commit/fdcd1d6a11c1419c7a86cd0a7e67132989d06305), where characteristic 2 is exceptional at the first coefficient depth. This is finite Artin descent, not an analytic absolute shtuka construction.

Let \(G=C_{2^m}=\langle g\rangle\), \(m\ge2\), and put \(n=2^{m-1}\). Consider integral \(G\)-lattice extensions \(E\twoheadrightarrow\mathbb Z_2\) splitting on every proper subgroup, not splitting on \(G\) after reduction modulo 2, and with the reduced action faithful on \(\Phi(G)=\langle g^2\rangle\). The sharp minimum **total rank** is
\[
                         \boxed{n+3}.
\]
At depth at least two the corresponding minimum is \(n+2\). The extra first-depth direction separates two otherwise identical binary readouts.

## Lower bound: the same bit would have to be both zero and one

Faithfulness on the cyclic Frattini group is equivalent to detecting its involution \(g^n\). Rationally this requires the primitive \(2^m\)-cyclotomic summand, of dimension \(n\). The fixed lattice \(E^\Phi\) has an augmentation-one vector by local splitting and no reduced global frame; its rank is at least two. If the total rank were at most \(n+2\), then this fixed lattice would have rank exactly two, and the quotient lattice \(L=E/E^\Phi\) would be entirely the single rational cyclotomic summand. The fixed lattice is saturated, as follows immediately from torsion-freeness of \(E\), so the sequence is split as \(\mathbb Z_2\)-modules.

The rank-two fixed lattice is the regular \(C_2\) block: take \(u\) with augmentation one, set \(v=gu\), and note that \(v-u\) must generate the rank-one kernel. If it were twice an integral vector, \(u\bmod2\) would already be a global frame. The generator acts by swapping \(u,v\). On the quotient \(L\) it acts by \(A=\zeta_{2^m}\). Every stable lattice in that cyclotomic line is a fractional ideal of \(\mathbb Z_2[\zeta_{2^m}]\), a DVR: the translated minimal polynomial \((X+1)^n+1\) is Eisenstein, with uniformizer \(\zeta_{2^m}-1\). Hence its reduction \(\bar A\) is one unipotent Jordan block of size \(n\) over \(\mathbb F_2\), since the cyclotomic polynomial reduces to \((X-1)^n\). Write \(q\ne0\) for its unique fixed line generator.

Choose an integral complement to \(E^\Phi\) and correct its lifts to have zero augmentation by subtracting the appropriate multiple of \(u\). Then the block form of \(g\) is
\[
 (e,l)\longmapsto (P e+c(l)(u-v),A l),
\]
where \(P\) swaps \(u,v\) and \(c:L\to\mathbb Z_2\) is integral.

* A reduced global frame must have an augmentation-one coarse component and an \(\bar A\)-fixed quotient component. On the coarse block the former has coboundary \(u-v\) mod 2, independently of its choice. Thus a global frame exists exactly if \(\bar c(q)=1\).
* The involution \(g^n\) acts by the identity on the coarse block and minus identity on the quotient. Its off-diagonal block modulo 2 is
\[
 (u-v)\bar c(1+\bar A+\cdots+\bar A^{n-1})
    =(u-v)\bar c(\bar A-I)^{n-1}.
\]
Its image test is exactly \(\bar c(q)\), since \((\bar A-I)^{n-1}\) maps onto that same fixed line. Thus it is detected exactly if \(\bar c(q)=1\).

Nonsplitting needs zero; faithfulness needs one. No nonsplit rank-\(n+2\) lattice can satisfy both.

## Upper bound: put the detector in its own augmentation-zero direction

Keep the standard rank-two regular block inflated from \(C_2\), with its usual augmentation, so that all proper subgroups split but the global frame fails modulo 2. Separately add a rank-\(n+1\) block on \(\mathbb Z_2\oplus L\) with zero augmentation, generator
\[
 (b,l)\mapsto (b+c(l),A l)
\]
and choose \(c\) with \(\bar c(q)=1\). This is a \(G\)-action: \(A^{2n}=1\) and the off-diagonal sum through \(2n\) vanishes by \(A^n=-I\). Its \(n\)-th power is nonidentity modulo 2 by the same nilpotent calculation, so it is faithful on \(\Phi\) there. A zero-augmentation direct factor cannot create a missing coarse frame. This attains total rank \(n+3\).

For instance \(C_4\) needs total rank five at the first dyadic layer (four at the second), and \(C_8\) needs seven (six at the second). The rank penalty is not the degree of the cyclotomic field; it is one independent coarse direction to hold a binary readout that would otherwise coincide with the splitting bit.
