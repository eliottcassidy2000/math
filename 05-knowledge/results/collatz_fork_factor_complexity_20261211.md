# An infinite integer fork must have more than three factors per slot

**Proved, conditional only on the existence of a survivor of the specific 16-visible-digit fork.** Let \(A=2^{90}\), \(B=3^{43}\), \(q=A/B\). Encode the two returns by short \(=0\), long \(=10\); the second slot of a long is padded. If an infinite positive integer trajectory stays at the fork, the padded binary word \(b\) must satisfy
\[
 \liminf_{n\to\infty}\frac{p_b(n)}n
 \ \ge\ \frac{\log B}{\log q}=3.119631825\ldots ,
\]
where \(p_b(n)\) counts distinct length-\(n\) contiguous factors. The same bound holds for the five-window word, and for the unpadded two-return word whenever it has a limiting long frequency. Without that frequency assumption the unpadded lower bound is half the displayed constant, already excluding Sturmian and quasi-Sturmian return words. This neither constructs nor excludes a full survivor.

## A repeated block forces a large gap in heights

Use the literal padded affine relation from [the five-window encoding](hadamard_collatz_fork_unlabelled_five_mahler_windows_20261211.md):
\[
 X_{i+1}=qX_i-c/B-q\delta b_i,\qquad AX_i\in\mathbb Z .
\]
The enlarged lattice matters: a ghost reading need not be integral, although this one fixed denominator clears all readings. The bounded real shadow gives \(X_i=zq^i+r_i\), with \(z>0\) and \(1<r_i<4\). Start at a genuine slot, so \(X_0\ge11442035\) and \(z=X_0-r_0\); the readings are strictly increasing, since \(z(q-1)>3\). Any initial ghost can be discarded without reducing the lower bound on complexity.

If the \(n\) bits starting at \(i<j\) agree, take the difference of their identical affine compositions. It gives the exact gap law
\[
 A(X_{j+n}-X_{i+n})=q^n A(X_j-X_i).
\]
Both sides before multiplication by \(q^n\) belong to \(\mathbb Z\). Coprimality forces \(B^n\mid A(X_j-X_i)\). In particular
\[
     B^n\le A(X_j-X_i)<A(X_0+4)q^j.
\]
All \(n\)-factors with starting index \(j<(n\log B-\log(A(X_0+4)))/\log q\) are therefore distinct. This is an explicit finite-prefix obstruction, stronger than just an asymptotic language count. At the first disagreement the affine terms no longer cancel; there is no assertion that neighboring words give a gap divisible by \(B^n\). The fact \(3.1196\ldots>3\) is exactly \(3^{172}>2^{270}\). The five window labels project to the padded bits, so they cannot have lower factor complexity.

This adapts the repeated-factor denominator mechanism in [Dubickas's rational-powers paper](https://www.impan.pl/shop/en/publication/transaction/download/product/82938) and the repository's [archived Mahler/Collatz complexity interface](mahler_collatz_sources_logarithmic_memory_20261014.md), rather than importing a bound for Mahler's different \(3/2\) coding. The point here is that the two return maps have different clocks, but their correctly padded affine recurrences have the *same* slope and one bounded denominator. Finite endpoint phase distributions do not make the bits in a single infinite trajectory random or independent.

## Return clock versus slot clock

Let \(S_j\) be the padded slot index of genuine return index \(j\). Equal length-\(n\) factors in the unpadded return word give equal padded blocks of length \(m=S_{i+n}-S_i=S_{j+n}-S_j\ge n\), and the necessary inequality is \(m\log B\le S_j\log q+\log(A(X_0+4))\). Since \(S_j\le2j\), the unconditional complexity slope is at least \(\log B/(2\log q)\).

If the limiting long frequency is \(\rho\), then \(S_k=(1+\rho)k+o(k)\). Uniformly in \(i,j\le Cn\) for any fixed \(C\), the errors here and at \(i+n,j+n\) are \(o(n)\): bound late indices by the definition of the limit and the finitely many early ones separately. Thus \(m=(1+\rho)n+o(n)\) and \(S_j=(1+\rho)j+o(n)\). The factor \(1+\rho\) cancels in the gap law, recovering the full lower slope in the genuine clock. In either clock the exceptional survivor problem is still open for higher-complexity words.
