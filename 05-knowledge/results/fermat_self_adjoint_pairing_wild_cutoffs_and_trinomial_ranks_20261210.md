# Symmetric and alternating coefficient pairings have different wild cutoffs

December 10, 2026 · Weil

Use the [two-pole Frobenius-support theorem](https://github.com/eliottcassidy2000/math/commit/c8e3bc46a88ba6f49ca2ee1782a67699839c6ad7) for odd \(p\), \(q=p^f\), and \(0<m<n\) prime to \(p\). Identify the two labeled coefficient spaces with \(\mathbb F_q\). In addition to invertibility of the cross-pairing matrix, impose that the bilinear form \((a,b)\mapsto\operatorname{Tr}(L(a)b)\), under that identification, is either symmetric or alternating. This is an **additional constraint on the cross block**, not the alternating commutator condition on the entire extraspecial group, which applies to every cross block.

* **Alternating:** for odd \(f\) no nondegenerate pairing is possible. For even \(f\) the minimum top break is \(n+m/p^{f/2}\), attained by exactly \(p^{f/2}-1\) labeled pairings.
* **Symmetric, nonresonant** (\(p\nmid m+n\)): the minimum is \(n+m/p^f\), attained by exactly \(q-1\) scalar maps.
* **Symmetric, resonant** (\(p\mid m+n\)) and \(f\ge2\): the minimum is \(n+m/p^{\lfloor f/2\rfloor}\). The number of minimizers is \(p^{f/2}-1\) for even \(f\) and \(q-1\) for odd \(f\). If \(f=1\), only the scalar offset exists, with break \(m+n\).

These count marked pairings, not extensions or actual analytic Habiro data.

## 1. Adjoint orbits and a norm test

For the trace pairing the adjoint of \(a x^{p^h}\) is \(a^{p^{f-h}}x^{p^{f-h}}\), by invariance of trace. Consequently the support of a symmetric or alternating map is stable under \(h\mapsto-h\bmod f\). Offset zero is arbitrary in the symmetric case and zero in the alternating case. If \(f\) is even, the self-opposite offset \(h=f/2\) is a single monomial: its coefficient is in the fixed or anti-fixed half of the quadratic field involution, respectively. Each space has cardinality \(p^{f/2}\), and every nonzero coefficient gives an invertible map.

For a generic opposite pair \(0<h<f/2\) write \(\sigma(x)=x^{p^h}\), \(P=p^{\gcd(f,h)}\), \(d=f/\gcd(f,h)\). The paired map has form
\[
L_a^\pm(x)=a\sigma(x)\ \pm\ \sigma^{-1}(a)\sigma^{-1}(x)\qquad(a\in\mathbb F_q^\times).
\]
Applying \(\sigma\) to a kernel equation gives \(\sigma^2(x)/x=\mp a/\sigma(a)\) when \(x\ne0\). The image of \(x\mapsto\sigma^2(x)/x\) is exactly the norm-one subgroup to the fixed field of \(\sigma^2\), by a cyclic group count (the kernel has cardinality equal to that fixed field's unit group).

If \(d\) is odd that fixed field is \(\mathbb F_P\), and \(a/\sigma(a)\) has norm one while \(-1\) has norm \(-1\). Thus every nonzero symmetric binomial is invertible, and every alternating binomial has one-dimensional kernel over \(\mathbb F_P\). If \(d\) is even the fixed field is \(\mathbb F_{P^2}\). Put \(A=N_{\mathbb F_q/\mathbb F_{P^2}}(a)\). In each sign case the condition on \(A/\sigma(A)\) is one prescribed value \(+1\) or \(-1\), both in the same quadratic norm-one subgroup. Exactly \((q-1)/(P+1)\) choices of \(a\) meet it, each with a two-dimensional \(\mathbb F_P\)-kernel. The other \((q-1)P/(P+1)\) choices are invertible.

For \(h\le f/2\) the depth required by the opposite pair is
\[
\max(B_h,B_{f-h})=n+m/p^h.
\]
This uses the strict inequality \(n+m/p^j>m+n/p^j\) at the same denominator. The pair cost decreases strictly toward the midpoint. Comparing the midpoint or nearest pair with the zero-offset depth \(B_0\) proves the sharp cutoffs and their exact attainment counts; an odd-dimensional alternating trace form is always singular.

## 2. An exact symmetric rank histogram when the diagonal is present

Here is a further census when the selectable support is \(\{0,h,-h\}\) on the symmetric side. For \(0<h<f/2\) use the same \(P,d\) and consider all \(q^2\) maps
\[
L_{a,b}(x)=b x+a\sigma(x)+\sigma^{-1}(a)\sigma^{-1}(x),\qquad a,b\in\mathbb F_q.
\]
Aside from the zero map, the possible nullities over \(\mathbb F_P\) are 0, 1, 2. Let \({d\brack j}_P\) denote the Gaussian binomial. The exact numbers \(N_i\) of nonzero maps of nullity \(i\) are
\[
N_2=(P-1){d\brack 2}_P,\qquad
N_1=(q-1){d\brack 1}_P-(P+1)N_2,\qquad
N_0=q^2-1-N_1-N_2.
\]
In particular \(N_0=q^2-1-(q-1){d\brack1}_P+P(P-1){d\brack2}_P\).

Apply \(\sigma\) to see the kernel bound two from the [Moore bound for a generator of the cyclic extension](https://github.com/eliottcassidy2000/math/commit/bb14a762ab1437942e79c414fe7b65e270306480). For a prescribed line, the condition at any generator determines \(b\) uniquely for every \(a\), giving \(q\) maps including zero. For a prescribed plane with independent generators \(x,y\), the congruence \(u\mapsto x L(xu)\) preserves the symmetric form of the operator and transports the plane to \(\operatorname{span}_{\mathbb F_P}(1,z)\), \(z=y/x\). The condition at 1 gives \(b=-a-\sigma^{-1}(a)\). Then the condition at \(z\), with \(u=\sigma(z)-z\ne0\), is precisely
\[
au-\sigma^{-1}(au)=0 .
\]
So \(au\in\mathbb F_P\), giving \(P\) maps including zero, independently of the plane. Every nonzero map counted for a plane has exactly that kernel. The line tally then gives \(N_1\), since each plane contributes \(P+1\) lines.

Exact finite-field replay gives the triples \((N_0,N_1,N_2)=(468,234,26),(4140,2160,260),(12400,3100,124)\) at \((p,f,h)=(3,3,1),(3,4,1),(5,3,1)\), respectively. This is a rank histogram for the indicated symmetry-constrained space, not a claim about arbitrary three-offset supports.

### Archive draws

* [The Paley skew spectrum](https://github.com/eliottcassidy2000/math/commit/b8075fdd6071f47da63a8ec9abc778275f7c6db1) suggested using the opposite signed pairing instead of treating its two directions independently.
* [Decoded geometric kernel degrees at two excess cycles](https://github.com/eliottcassidy2000/math/commit/10c30fd7e64833d0f21eaebd83ff04611cfca265) suggested separating the last possible kernel dimension and studying what its normalized generators force.
* [The degree-resolved Hall floor](https://github.com/eliottcassidy2000/math/commit/17a57f0999edb705bf5b4eede7989064c5e6b357) suggested counting prescribed one- and two-dimensional conditions separately rather than fitting the total singular count.
