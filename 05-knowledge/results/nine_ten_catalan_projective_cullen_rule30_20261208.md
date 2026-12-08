# Nine coarse addresses, ten marked points: Catalan, Cullen–Woodall, and Rule 30

This extends the [ternary Moore/Berggren return](nested_bucket_ternary_moore_cover_berggren_20261208.md), [Cullen–Woodall and Carmichael spokes](cullen_woodall_carmichael_spokes_20261208/README.md), and the [23–89–3851 clock](three_prime_clocks_23_89_3851_pythagorean_fold_20261208.md). There are two distinct meanings of nine: a cyclic carry set \(\mathbb Z/9\) and a depth-two vector set \(\mathbb F_3^2\). Choosing the nine vectors as the finite points over \(\mathbb F_9\) gives a natural tenth point, infinity, but does not preserve cyclic carries as field translations.

## What the tenth point changes

There is a genuine projective \(3^k\)-cycle on exactly \(3^k\) points in the even-field chart \(\mathbb P^1(\mathbb F_q)\) precisely when \(q=3^k-1\) is an even prime power: the regular action of \(\mathbb F_{q^2}^{\times}/\mathbb F_q^{\times}\) has order \(q+1\). This requires \(q=2^r\). The \(k=1,q=2\) case is immediate; for \(k>1\), [Mihăilescu's theorem](https://doi.org/10.1515/crll.2004.048) forces \(3^2-2^3=1\). **Depth two is the only nontrivial ternary depth that fits this exact even-field projective carrier.**

Thus the nine-word carry which cannot rotate the rational Berggren slopes by a single rational Möbius map can rotate the nine points of \(\mathbb P^1(\mathbb F_8)\) by one finite-field Möbius map. Marking a tenth point via \(\mathbb F_9\cup\{\infty\}\) changes the geometry: the additive group is \(C_3^2\), not \(C_9\), and a Möbius map fixing infinity is affine. The affine group in characteristic 3 has no element of order 9 (a nonidentity multiplier conjugates to scaling of order dividing 8; a translation has order 3). Even without requiring the mark fixed, \(\mathrm{PGL}_2(9)\) has no order nine: projectively, a repeated eigenvalue gives a unipotent of order 3, and distinct eigenvalues yield order dividing 8 or 10. Its nonsplit torus can instead rotate **all ten** points and moves the mark. Adding the point as a set is easy; keeping the previous rotation projective is impossible on this carrier.

The prime quartet is encoded by the two adjacent simple group orders:
\[
|\mathrm{PSL}_2(8)|=8\cdot9\cdot7=72\cdot7,\qquad
|\mathrm{PSL}_2(9)|=9\cdot8\cdot5=72\cdot5.
\]
The common 72 contains 2 and 3; the remaining prime is 7 on the nine-point side and 5 on the ten-point side. This is a contrast of orders, not a common subgroup of order 72 being asserted. The latter group is the familiar simple \(A_6\).

## Exact perfect-power boundary for the signed dyadic numbers

Let \(C_n=n2^n+1\) be Cullen and \(W_n=n2^n-1\) Woodall, \(n\ge1\). Their first informative pair is \(C_2=9,\ W_2=7\) around the Catalan center \(8=2^3\); the next is \(C_3=25,\ W_3=23\) around 24. The complete perfect-power result is:
- The only Cullen perfect powers \(>1\) are \(9=3^2\) and \(25=5^2\).
- No Woodall number \(>1\) is a perfect power.

Proof. For an odd exponent \(r\ge3\), write \(Y=n2^n\). In \(x^r-1=Y\) the quotient by \(x-1\) is odd and exceeds \(Y^{2/3}\); in \(x^r+1=Y\) the quotient by \(x+1\) is odd and exceeds \(Y^{2/3}/2\). This uses \(x\) odd and respectively \(x-1<Y^{1/r}\), \(x+1<2Y^{1/r}\). Either factor must divide the odd part of \(n\), but the bounds exceed \(n\) (the minus-sign-side bound uses \(n\ge2\), as \(W_1=1\)). An even exponent would imply a square. Woodall numbers for \(n\ge3\) are \(7\bmod8\), with \(W_2=7\) also impossible. If \(C_n=x^2\) for \(n\ge2\), consecutive integers \((x-1)/2,(x+1)/2\) multiply to \(n2^{n-2}\). Exactly one contains all \(2^{n+v_2(n)-2}\) of the power of two; its odd neighbor is at least \(2^{n+v_2(n)-2}-1\). Thus the odd part of \(n\) is at least that quantity. This fails for \(n\ge5\) by \(2^{n-2}-1>n\), and at \(n=4\) by direct substitution. Check \(n=1,2,3\). The quartet \(2,3,5,7\) thus also reads as the two surviving Cullen indices, the roots 3 and 5, and the first nontrivial Woodall value 7.

A different exact statement at dyadic indices: for \(n=2^k\) with \(k\ge1\), \(C_n=2^{2^k+k}+1\) is never prime, since \(2^k<2^k+k<2^{k+1}\) and a prime \(2^m+1\) requires \(m\) to be a power of two. The minus sign is a different test: \(W_2=7\), \(W_4=63\), \(W_8=2047=23\cdot89\). These identities integrate the prior dyadic marked tournament spokes but the perfect-power theorem is not a primality classification on arbitrary indices.

## Carmichael: distinguish two losses

The three modular unit groups around this hinge have \(\varphi(8),\varphi(9),\varphi(10)=(4,6,4)\), but their Carmichael exponents are \(\lambda(8),\lambda(9),\lambda(10)=(2,6,4)\): \(C_2^2,C_6,C_4\). Counting units alone misses the difference between the two bookends. The complete inverse-totient fibers here are \(\varphi^{-1}(4)=\{5,8,10,12\}\), \(\varphi^{-1}(6)=\{7,9,14,18\}\) (restrict \(p-1\) to divide the target and test the allowable prime powers). This only verifies nonsingleton fibers in these examples, not Carmichael's totient conjecture.

Conversely the exponent alone can miss whether adding a prime creates a new divisibility failure. At the archived \(1105=5\cdot13\cdot17\), adjoining 3 gives \(3315\): \(\lambda\) is 48 in both cases, but \(1104\) is divisible by 48 and \(3314\) is not. For any Carmichael integer \(N\) and prime \(p\nmid N\), [Korselt's criterion] reduces the extension test to
\[
\lambda(N)\mid p-1\quad\text{and}\quad p-1\mid N-1 .
\]
Indeed \(pN-1\) is \(p-1\) modulo \(\lambda(N)\), and is \(N-1\) modulo \(p-1\). At 1105 the only candidate \(p-1\)'s are 48 and 1104, neither yielding a prime. This makes the “one new mark” obstruction exact rather than attributing it to unchanged unit-group exponent.

## Rule 30: what actually lifts to an odd Moore cover

Use [Wolfram's local rule](https://files.wolframcdn.com/pub/www.wolframscience.com/nks/nks-ch3.pdf#page=63) \(y_i=x_{i-1}\oplus(x_i\lor x_{i+1})\). A base-period \(m\) output is repeated on the \(d\)-sheet ring. Trace a preimage backwards with the four states \((x_i,x_{i+1})\). With state numbers \(00,01,10,11\), the single-letter maps for output bits 0 and 1 are respectively
\[
F_0=(0,2,3,3),\qquad F_1=(2,0,1,1).
\]
One output period defines a return map \(G\) on four states by composition in reverse spatial order. Periodic-ring preimages on length \(dm\) correspond exactly to \(\operatorname{Fix}(G^d)\); the ones repeating from the base are \(\operatorname{Fix}(G)\).

If the base word contains 0, its \(F_0\) step has image \(\{0,2,3\}\), and either possible next step merges 2 and 3. Thus after repeating the word its stable return rank is at most two. Odd \(d\) can add no new closed state. For an all-one word, \(F_1\) instead has the single three-cycle \(0\to2\to1\to0\), plus a transient. Therefore on an odd-degree cyclic cover **the only new preimages of a repeated output arise for all ones, when \(3\nmid m\) and \(3\mid d\)**. They are exactly the three phases of the repeated period-three word \(100\). Their next two outputs are all ones and all zeros. The local OR is not replaced by a linear projection across arbitrary sheets; this is an exact backward count with named boundary states.

On an odd ring of length \(L\), the entire eventual basin of zero contains exactly 2 states if \(3\nmid L\), exactly 8 if \(3\mid L\). First, zero has only the two constant preimages. All ones has the three singleton phase words if and only if a period of three fits. On a three-cell ring the eight words form the full depth profile \(1,1,3,3\): zero, ones, singletons, doubletons in reverse order from zero; check by the local formula. For odd \(L/3\) the preceding return argument forbids new non-period-three preimages of any repeated three-letter word, including all ones, so the8 states close the full backward basin. In particular the old Moore tower \(C_7\leftarrow C_{21}\leftarrow C_{63}\) has basin sizes \(2,8,8\); the first ternary lift creates the missing three phases, the next adds nothing to this basin. The eight here are an actual embedded Boolean cube of three-cell configurations, not a numerical identification with the eight nonzero finite-field words. This is a finite-period theorem, not a claim about the growth or randomness of the infinite single-seed Rule 30 pattern.
