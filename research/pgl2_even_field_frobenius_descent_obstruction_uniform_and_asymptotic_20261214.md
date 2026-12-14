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

### The translated upper envelope is saturated uniformly, down to logarithmic sizes

The [translated-only descent criterion](https://github.com/eliottcassidy2000/abstract-structures/blob/c96a492ab5a8e91f64ac65f99ed21fb607cd6232/cards/marked-ray-escape/quadratic-descent-obstruction.md) rules out *all* other coset classes exactly, not just asymptotically: for a torus twist, an odd power is conjugate to pure Frobenius. Consequently the obstruction count \(O_s\) is zero unless \(s\equiv0,1\pmod4\). Write \(N=q^2/4\), \(s=4m+\epsilon\), \(\epsilon\in\{0,1\}\). For every fixed \(\delta>0\) there is a sharper uniform asymptotic:
\[
 O_s=\frac{1+o(1)}q\binom{N}{m}
 \quad\text{whenever }\min(m,N-m)\ge(6+\delta)\log q.
\]
Here \(\log\) means the natural logarithm. The upper bound \(q^{-1}\binom{N}{m}\) holds without the size restriction, and the other result also gives the minimal repairing extension \(\mathbb F_{q^4}\) for every obstruction.

For the lower bound, condition the infinity bit to be \(\epsilon\) and give the \(N\) finite cycle bits independent Bernoulli probabilities \(\rho=m/N\). For a candidate extra projectivity \(g\), use the same undirected relation graph on cycles as above. At least \(J=N-q/2-9/4\) finite cycle variables are incident to a nontrivial component, since at most one active orbit can be infinity. A free component of \(k\ge2\) finite variables has probability \(\rho^k+(1-\rho)^k\le(\rho^2+(1-\rho)^2)^{k/2}\) of being constant, by monotonicity of finite \(\ell^p\) norms. If the component contains infinity, each of its \(k\) finite variables must equal the prescribed bit; the same bound applies for any \(k\ge1\). Thus the total probability of an extra projectivity is bounded by
\[
 |G|\bigl(\rho^2+(1-\rho)^2\bigr)^{J/2}.
\]
Condition on exactly \(m\) selected finite cycles to make the distribution uniform at size \(s\). That event has probability at least \(c/\sqrt{1+\min(m,N-m)}\) for an absolute \(c>0\), by Stirling at the mean. By complement assume \(m\le N/2\). When \(m\le\sqrt N\), the exponent of the bound is at most \(-(1-O(1/q))m\), using \(\log(1-2\rho(1-\rho))\le-2\rho(1-\rho)\). Since \(|G|<q^6\), the conditional failure probability is \(o(1)\) uniformly for \(m\ge(6+\delta)\log q\). For \(m>\sqrt N\) the exponent is at most \(-(1-O(1/q))m/2\), again giving uniform \(o(1)\). Each resulting bank with precisely the two-element linear stabilizer certifies an obstructed orbit, and the translated coset pair count converts the resulting fraction into the displayed asymptotic. Thus the translated estimate is not only sharp at the middle: it remains asymptotically sharp until the number of chosen cycles or unchosen cycles is only logarithmic.

### Sharper sparse cutoff: seven chosen (and seven unchosen) four-cycles suffice

In fact the uniform saturation holds for every \(\min(m,N-m)\ge7\) as \(q\to\infty\). The earlier Bernoulli estimate handles \(m\ge7\log q\) after complementing if needed. For \(7\le m\le7\log q\), count the graph constraints at fixed size instead of tilting to Bernoulli measure.

For a given extra \(g\), at most \(L_1\le q/2+3\) finite-bit components are singletons: an isolated finite \(\tau\)-cycle requires all four sites to map within the same cycle, and there are at most \(2q+6\) such sites. The component touching infinity can add at most one more singleton after forgetting its infinity variable. Replace its prescribed bit by a free bit for an upper bound. Every other component has size \(k\ge2\) in finite bits, and there are at most \(N/2\) such components. For \(0<v\le1\), the number of invariant selections of \(m\) finite cycles is at most
\[
 v^{-m}(1+v)^{L_1}\prod_{k\ge2}(1+v^k)
 \ \le\ v^{-m}\exp(L_1 v+Nv^2/2),
\]
where the product is over the nonsingleton components. Set \(v=\sqrt{m/N}\) and divide by \(\binom N m\ge(N/m)^m\). This bounds the probability of the extra projectivity by
\[
 (m/N)^{m/2}\exp(m/2+O(\sqrt m)).
\]
Summing over at most \(q^6\) projectivities is \(o(1)\) uniformly on \(7\le m\le7\log q\): in this interval the bound is at most \(q^6[(C\sqrt{\log q})/q]^m\) for an absolute constant \(C\). Its largest value over that interval occurs at \(m=7\) and tends to zero. Thus the translated count saturates even for a bounded number of selected four-cycles, with the proved cutoff seven rather than a growing guard.
