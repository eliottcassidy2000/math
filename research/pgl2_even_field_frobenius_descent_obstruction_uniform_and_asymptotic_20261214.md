# The even-field coset census separates a fixed class from a descended chart

Write \(L=\mathbb F_{q^2}\), with \(q\) a power of two, \(G=\operatorname{PGL}_2(L)\) and \(\sigma:x\mapsto x^q\). Call a projective subset class *obstructed* if it is fixed by \(\sigma\) but contains no \(\sigma\)-invariant representative in \(\mathbb P^1(L)\). The [F₁₆ obstruction and crossed norm](https://github.com/eliottcassidy2000/math/blob/3a86186ce559f56d6a2323c78681e3b318c048d0/research/grassmann_F16_frobenius_stable_orbit_nonsplit_descent_20261214.md) and the [even-field coset cycle index](https://github.com/eliottcassidy2000/math/blob/2ba6d94d72545e1d4222637582a27f5e9e432984/research/pgl2_quadratic_frobenius_coset_exact_even_field_cycle_index_20261214.md) combine to give:

- Obstructions exist for **every even \(q\ge4\)**, not at \(q=2\). The witnesses here admit a chart over \(\mathbb F_{q^4}\) invariant under \(x\mapsto x^q\); no smaller field containing \(L\) works.
- The number of obstructed classes is asymptotic to \(2^{1+q^2/4}/q\).
- Among \(\sigma\)-fixed classes the fraction obstructed is asymptotic to
\[
 (q^2-1)2^{-q^2/4-q/2}.
\]
At either of the two central subset sizes this fraction has an extra factor \(\sqrt{2}\).

## A generic translated-Frobenius chart has exactly two linear symmetries

Choose \(a\) of trace 1 from \(L\) to \(\mathbb F_q\) and consider \(\tau(x)=x^q+a\). It has four-cycles on the finite addresses and fixes infinity. Its square \(t:x\mapsto x+1\) is the only linear symmetry forced on a union \(B\) of its site cycles. Choose such a union uniformly, with one bit per cycle.

For any \(g\in G\) different from \(1,t\), there are at most \(2q+6\) sites \(x\) with \(gx\) in the same \(\tau\)-cycle as \(x\). Indeed count the equations \(gx=\tau^j x\) for \(j=0,1,2,3\). The ordinary two have at most two solutions each. The two semilinear equations have at most \(q+1\) each: a semilinear projectivity with three fixed sites becomes pure \(\sigma\) after normalizing the three sites, and otherwise has at most two fixed sites. Thus at least \((q^2-2q-5)/4\) site cycles have an outgoing relation to a different site cycle under \(g\). In the undirected graph these relations generate, every component touching such a cycle has at least two vertices. Requiring \(gB=B\) makes the selection bit constant on each component, costing at least \((q^2-2q-5)/8\) independent bits. Consequently
\[
 \Pr(\mathrm{Stab}_G(B)\ne\langle t\rangle)
 \ \le\ |G|\,2^{-(q^2-2q-5)/8}.
\]
This is less than one for every power of two \(q\ge16\) (already \(q=16\) gives \(2^{24-219/8}<1\)), and tends rapidly to zero.

When the linear stabilizer is exactly \(\langle t\rangle\), the only twisted lifts of \(\sigma\) preserving the bank are \(\tau\) and \(\tau^3\). Both have order four: neither can be conjugate to the pure involution. The full stabilizer above the Galois group is the nonsplit extension \(C_2\to C_4\to C_2\). Over \(\mathbb F_{q^4}\) the same semilinear map has fourth power literally 1 even as a two-by-two upper-triangular matrix-semilinear operator: the four translations sum to 0. Galois descent by its fixed-vector basis gives the repaired chart. Minimality follows by restricting any putative descent lift to the old line, where it must have order four, just as in the F₁₆ proof.

At \(q=4\) use the cited eight-point witness. At \(q=8\) take polynomial bit addresses in \(\mathbb F_2[z]/(z^6+z+1)\), \(a=34\), and the union of two \(\tau\)-cycles \((0,34,1,35)\), \((2,46,3,47)\). The trace of 34 is 1. For the ordered frame \((0,34,1)\), among the \(8\cdot7\cdot6\) possible image frames in the bank the only set-preserving ones are \((0,34,1)\), \((1,35,0)\): normalize source and target frames to \((\infty,0,1)\) and compare the eight normalized addresses. Thus its linear stabilizer is exactly the required translation of order two. At \(q=2\) all projective classes are distinguished by cardinality alone (three-transitivity and complements), and each size has a pure-Frobenius-invariant subset.

## Asymptotic: the translated class is the first non-descending term

Count pairs \((B,g\sigma)\) with \(g\sigma(B)=B\). Each \(\sigma\)-stable projective orbit contributes exactly \(|G|\) pairs, regardless of its stabilizer. For an obstructed orbit no such pair has \(g\sigma\) in the pure-Frobenius conjugacy class. The even-field cycle index gives weight \(1/q\) to the translated class, so its unrestricted contribution divided by \(|G|\) is \(2^{1+q^2/4}/q\). Almost all of these pairs have exactly the two-element linear stabilizer by the preceding union bound, and hence certify genuinely obstructed orbits. All other non-pure coset classes have at most \(q^2/6+O(q)\) cycles, because their torus order is at least three. Their total is exponentially smaller. These matching bounds prove the asymptotic count.

The [asymptotic count of all Frobenius-stable classes](https://github.com/eliottcassidy2000/abstract-structures/blob/7980acf5cab67dabe70968a8ed6dec8b620a9d4b/cards/marked-ray-escape/frobenius-orbit-asymptotics.md) is the leading pure-Frobenius term \(2^{1+(q^2+q)/2}/[q(q^2-1)]\). Dividing gives the displayed fraction. At middle size \(q^2/2\), the translated term is \(q^{-1}\binom{q^2/4}{q^2/8}\). Its coefficient as a fraction of its value at 1 is asymptotic to \(\sqrt{2}/(q\sqrt{\pi})\), whereas the corresponding pure-Frobenius fraction is \(1/(q\sqrt{\pi})\). The union-bound error still vanishes after conditioning on a central size, which has probability of order \(1/q\). Complement gives the same result at \(q^2/2+1\).

The distinction is between a rational *orbit* and a rational reduced divisor in an actual coordinate chart. These calculations do not assume that the first property implies the second. The same three archive transfers used for the F₁₆ witness (Farey dart gluing, marked Tate comparisons, and Collatz residual packets) reappear as the three steps here: build an honest coherent lift, measure its norm defect, then change field just enough to remove that defect.
