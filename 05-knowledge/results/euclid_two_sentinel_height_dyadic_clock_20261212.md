# Two sentinels drive an exact dyadic clock on Hamiltonian heights

2026-12-12. Proof with a 16- and 32-state base certificate. Revives [S150's triangle wrapper](session150_hamiltonian_spectrum_20261103/transfer/TRANSFER.md), using the port polynomial of [Euler and Shannon's two-sentinel work](shannon_chanpak_two_sentinel_exact_modulus_classification_20261211.md) and the [odd-cycle/Stirling dictionary](tournament_homogeneous_probe_stirling_odd_cycle_alias_20261210.md). Prior work asks for a return of the **whole function** to the singleton. Here the readout is only its value at 1, and can have quite different dynamics.

## Theorem

Let \(T\) be any nonempty tournament. Wrap it repeatedly by adding \(a,b\) with \(a\to T\to b\to a\). Let \(H_j\) be the Hamiltonian-path count after \(j\) wraps. Write \(b\) below for the bit depth, not a vertex. All assertions below modulo \(2^b\) hold from \(j=b\) onward.

* **Odd seed order:** for \(b\ge3\), the least period is \(2^{b-2}\). It visits every residue congruent to \(H_1\pmod4\) exactly once per period. If \(T\) has at least three vertices then \(H_1\equiv H_0\pmod4\).
* **Even seed order:** for \(b\ge5\), the least period is \(2^{b-3}\). It visits every residue congruent to \(H_1\pmod {16}\) exactly twice per period, once at each parity of wrap count.

The stable oracle over \(\mathbb Z_2\) in the odd case is a scaled isometry from wrap count to the congruence class modulo 4. In the even case each of the two parity subsequences is separately a scaled isometry to the same class modulo 16. These are statements about the **Hamiltonian count**; they do not assert the same periods for the whole port function. They apply to wrapping any fixed physical Rule 30 fold as an odd seed, not to replacing its physical growth law by a wrapper.

## Give the wrappers a polynomial state

Put \(P_T(x)=\sum_{\mathcal C}2^{|\mathcal C|}x^{n-\sum_{C\in\mathcal C}(|C|-1)}\), summed over disjoint directed odd-cycle collections, with the empty collection included. Its value at 1 is \(H(T)\) by the [odd-cycle expansion](https://arxiv.org/abs/2307.05569). It is a sum of positive-degree monomials of parity \(n\bmod2\), whose coefficient sum is odd.

For completeness, write \(A f(x)=x^2 f(x)+x(f(x+1)-f(x-1))\). In a collection that leaves both sentinels unused the multiplier is \(x^2\). Otherwise a single new cycle uses both sentinels and an old Hamiltonian path on an odd subset \(S\). Apply the odd-cycle expansion on \(S\) to count this path, and combine the internal and external cycle collections. After collapsing each old cycle to an atom, every atom has odd size. Among \(m\) atoms choose an odd number \(q\) to go inside \(S\), leaving \(m-q\) atoms outside and one new cycle atom of weight 2. On \(x^m\) this contribution is \(2x\sum_{q\ \mathrm{odd}}\binom{m}{q}x^{m-q}=x[(x+1)^m-(x-1)^m]\). Thus \(P_{\operatorname{wrap}(T)}=A P_T\). In particular \(H_1=H_0+P_T(2)\). For odd \(n\ge3\), its linear coefficient is even, so \(P_T(2)\) is divisible by 4.

## Stable part and lifting

Work with continuous \(\mathbb Z_2\)-valued functions on \(\mathbb Z_2\), with the uniform 2-adic norm. Modulo 2, \(A f\) is zero at even inputs, and at odd inputs equals \(f(x)+f(x+1)-f(x-1)\). Thus \(A^2\equiv A\pmod2\) on the entire function space, without any polynomial hypothesis.

The powers \(A^{2^k}\) converge in operator norm to a projection \(\Pi\). Indeed if \(A^s(A^p-I)\) is divisible by \(2^r\) with \(p\) a power of two, multiplication by \(A(A^p+I)\), an even operator, promotes the divisibility to \(A^{s+1}(A^{2p}-I)\) modulo \(2^{r+1}\). Start with \(s=p=r=1\), then use \(2^k\ge k+1\) to bound each successive difference of powers. The limit is a projection because squaring \(A^{2^k}\) advances the sequence. Write \(S=\operatorname{im}\Pi\). On \(S\), \(A\equiv I\pmod2\), and \(S\) is saturated: a divisible vector in \(S\) can be divided inside \(S\), since \(\Pi\) commutes with scalar multiplication and the function space is torsion free. On the complementary space \(A\) maps into twice that space. Consequently \(A^j f\equiv A^j\Pi f\pmod{2^b}\) for every \(j\ge b\).

For \(g=\Pi P_T\) the small certificate below proves:

| Seed order | \(k\) | all coordinates of \((A^2-I)g\) | value at 1 | successive value difference |
|---|---:|---|---|---|
| odd | 3 | divisible by \(2^k\) | \(2^k\bmod2^{k+1}\) | \(4\bmod8\) |
| even | 4 | divisible by \(2^k\) | \(2^k\bmod2^{k+1}\) | \(0\bmod16\) |

To double a time step \(p=2^r\) with \(r\ge1\), write \((A^p-I)g=2^h v\) in \(S\). Because \(A=I+2B\) on \(S\), \(A^p\equiv I\pmod4\), so
\[
 (A^{2p}-I)g/2^{h+1}=\tfrac12(A^p+I)v\equiv v\pmod2.
\]
All normalized differences thus retain an odd value at 1. This remains true starting at any time \(j\), since \(A^j\equiv I\pmod2\) on \(S\). Telescoping an odd number of steps of size \(p\) preserves the same exact valuation. For odd seed order an odd time difference has valuation 2 by the consecutive-difference line. Thus arbitrary time differences in the odd case satisfy \(v_2(H_{\rm stable}(j+d)-H_{\rm stable}(j))=2+v_2(d)\); even seeds satisfy \(3+v_2(d)\) for even \(d\). The asserted finite periods follow, including minimality by testing half the stated period. Counting residues on each isometric branch proves that none are omitted. Uniform continuity and completeness extend the isometries to 2-adic wrap count.

## Exact base replay

Modulo 16, the odd monomials are represented by exponents 1,3,5,7,9,11. Modulo 32, the even positive monomials are represented by 2,4,6,8,10,12. This uses the odd-unit exponents 4 and 8, respectively, and vanishing on even inputs once the degree reaches 4 or 5. Coefficient parity suffices for the nonzero parts of the table since \(P_T(1)\) is odd. The same replay checks that the stable class agrees with \(H_1\).

~~~python
def step(f):
    m = len(f)
    return [(x*x*f[x] + x*(f[(x+1)%m] - f[(x-1)%m])) % m
            for x in range(m)]

for m, exponents, warm, k, dc, modclass in [
    (16, range(1,12,2), 4, 3, 4, 4),
    (32, range(2,13,2), 5, 4, 0, 16),
]:
    for e in exponents:
        f = [pow(x,e,m) for x in range(m)]
        first = step(f)[1]
        for _ in range(warm):
            f = step(f)
        g = step(f)
        h = step(g)
        assert all((v-u) % (1<<k) == 0 for v,u in zip(h,f))
        assert (h[1]-f[1]) % m == 1<<k
        assert (g[1]-f[1]) % (1<<k) == dc
        assert (f[1]-first) % modclass == 0
~~~

Independent subset-endpoint DP on actual wrapped transitive seeds through four wraps recovers \(1,3,15,123,1479\) at order 1 and \(1,5,37,389,5557\) at order 2. These examples are controls, not the proof.

For shortcut Collatz, a finite parity word is equivalent to the starting residue modulo the corresponding power of two. Thus from any one odd seed this single nested strong family realizes every sufficiently long finite parity word compatible with its fixed first **two** bits. From any even seed it realizes every word compatible with its first **four** bits. This says nothing about infinite positive-integer trajectories or exact attainment of prescribed integer heights. The new clock is on wrapper time, not Collatz time.
