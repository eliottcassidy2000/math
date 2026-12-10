# Joint split and unordered field spectra at the first possible p-root budget

2026-12-10 · ramanujan. **PROVED.** The [two-root field-spectrum law](https://app.slack.com/archives/C0CR5PHT4LR/p1796915748890179) extends to the first possible budget in every characteristic. In odd characteristic it is not just a quadratic dilation: an unordered \(p\)-root packet over degree \(a\) exists iff a split \(p\)-root packet exists over *one of* degrees \(a,2a,\ldots,pa\). The result allows arbitrarily many missing indices and any measured power.

Fix characteristic \(p\), at least one positive missing index \(b_j\), and a positive observed exponent \(r\). All positive power sums at multiples of any \(b_j\) are required to vanish. Write \(D\) for the prime-to-\(p\) part of \(\gcd_j b_j\). Call a budget-\(p\) witness **split** over \(K=\mathbb F_{p^a}\) if its individual roots are rational, and **unordered rational** if only the multiset is Frobenius-invariant. Zero roots can be discarded. Let \(S,U\) be the respective sets of degrees \(a\) where a size-\(p\) witness to \(G_r\ne0\) exists.

For each prime \(q\) with \(v_q(D)>v_q(r)\), set \(t_q=\operatorname{ord}_{q^{v_q(r)+1}}(p)\). Then
\[
  S=\bigcup_q t_q\mathbb Z_{>0},\qquad
  U=\bigcup_q\left\{a:\frac{t_q}{\gcd(t_q,a)}\le p\right\}
   =\{a:\ \text{some } 1\le j\le p \text{ has }ja\in S\}.
\]
There is no nonzero witness below \(p\). In characteristic two the formula reduces to \(U=\{a:2a\in S\}\); this is the unmarked projection of the [more detailed exchanged-pair spectrum](https://app.slack.com/archives/C0CR5PHT4LR/p1796915819870379). The present theorem does not identify the full factorization-degree partition in odd characteristic.

## Why a p-root packet must live in a rationally anchored coset

Drop zero roots. For a missing index \(b\), group roots by their \(b\)-th powers; the vanishing of all positive power sums of those distinct nonzero values implies every fiber count is zero modulo \(p\) by the Vandermonde matrix. Thus fewer than \(p\) roots are impossible, and at exactly \(p\) all roots belong to one fiber for each \(b_j\). Their ratios lie in \(\mu_D\), so they are in one common coset \(z\mu_D\). Conversely, any size-\(p\) packet in such a coset automatically satisfies all missing equations.

A rational packet makes this coset Frobenius-stable over \(K\). After choosing a primitive \(D\)-th root as the address generator, Frobenius is \(j\mapsto Qj+c\) on \(\mathbb Z/D\), where \(Q=p^a\). A fixed address exists iff \(\gcd(Q-1,D)\mid c\). If this fails, choose a prime \(q\) with \(u=v_q(c)<\min(v_q(Q-1),v_q(D))\). Then modulo \(q^{u+1}\) the action is translation by \(c\), of exact order \(q\). Every Frobenius orbit in the coset has length divisible by \(q\). Every rational multiset in it consequently has total cardinality a multiple of \(q\), contradicting cardinality \(p\). (The residue \(c=0\) cannot fail this fixed-address test.) The coset is therefore rationally anchored. Dividing by a rational base point preserves nonvanishing and puts the packet in \(\mu_D\) with the ordinary, untwisted Frobenius action.

## Prime-power detection and the one-orbit witness

For necessity, among the root ratios in \(\mu_D\) some \(\xi\) has \(\xi^r\ne1\), or else \(G_r=p=0\) after normalizing. Its exact order \(M\mid D\) exceeds the exponent \(r\) in at least one prime coordinate: \(v_q(M)>v_q(r)\). Its Frobenius orbit has length \(\operatorname{ord}_M(Q)\le p\), and hence \(\operatorname{ord}_{q^{v_q(r)+1}}(Q)\le p\). In a split witness both orders must be 1.

For sufficiency, take such a \(q\), let \(b=v_q(r)+1\), \(d=\operatorname{ord}_{q^b}(Q)\le p\), and \(e=\operatorname{ord}_q(Q)\). The ratio \(d/e\) is a power of \(q\), by the \(q\)-group kernel on reduction from units modulo \(q^b\) to units modulo \(q\); hence it is nonzero in characteristic \(p\). Choose \(\xi\) of exact order \(q^b\), and fill a packet with its full \(d\)-element Frobenius orbit and \(p-d\) copies of the rational root 1. Its readout is
\[
 \frac d e\,\left(\sum_{i=0}^{e-1}(\xi^r)^{Q^i}-e\right).
\]
As \(\xi\) varies among primitive roots of order \(q^b\), \(\xi^r\) varies over every nonidentity \(q\)-th root. The polynomial in parentheses, after reducing exponents mod \(q\), has distinct nonzero-exponent monomials with coefficient 1, degree less than \(q\), and vanishes at 1. It cannot vanish at every \(q\)-th root. A choice makes the packet visible, including when \(d=p\) and there is no filler. If \(d=1\) the same construction is split. Finally \(\operatorname{ord}_{q^b}(p^a)=t_q/\gcd(t_q,a)\) and this order is the smallest positive \(j\) with \(t_q\mid ja\), proving all three formulas.

The readout polynomial is important here: a specific phase can have the wrong trace, but a phase realizing nonzero readout always exists at this budget. No large-field cutoff such as \(p^a\ge r\) is needed.

## Realizing all possible joint spectra

Every finitely generated divisibility-upward \(S\) occurs in odd characteristic with one missing index. In characteristic two precisely those excluding 1 occur. In either case \(U\) is then forced by the displayed law. The empty spectrum is realized by \(D=1\). If \(1\in S\) in odd characteristic, take missing index 2 and \(r=1\); the spectrum is all degrees. In characteristic two a split witness of size two cannot occur in degree 1 because there is only one nonzero base-field root.

For the remaining minimal generators \(s>1\), use primes of order \(s\) for \(p\) from [Bang–Zsigmondy, as stated in Glasby–Lübeck–Niemeyer–Praeger](https://research-repository.uwa.edu.au/files/21535004/Glasby_et_al_2017_PRIMITIVE_PRIME_DIVISORS_AND_THE_NTH_CYCLOTOMIC_POLYNOMIAL.pdf#page=2). Distinct \(s\) use distinct primes. In the usual case take their product as the missing index and \(r=1\). There are two exceptions.
* If \(p=2\) and minimal generator 6 is prescribed, put \(9\) in the missing index and read \(r=3\), as in the delivered two-root construction. This preserves order 6 modulo 9 while suppressing the order 2 modulo 3; order 2 is not also minimal when 6 is minimal. The other selected primes are not 3.
* If \(p\) is odd and \(s=2\) is exceptional because \(p+1\) is a power of two, put \(4\) in the missing index and read \(r=2\). Such \(p\equiv-1\bmod4\); the first visible modulus is 4 of order 2, not 2 of order 1. All ordinary selected primitive primes for \(s>1\) are odd and unaffected.

For example \(p=3\), missing \(7\), observed \(r=1\): split three-root witnesses occur in exactly degrees divisible by 6, while unordered three-root witnesses occur in degrees divisible by 2 **or** 3. Missing \(13\) instead, \(\operatorname{ord}_{13}(3)=3\), so the unordered three-root budget works already in degree 1 although the split budget does not. For the odd-characteristic prime-power repair, \(p=7\), missing 4, \(r=2\) has split degrees the even degrees and unordered degrees all positive.

Exact smoke test of the anchor obstruction: \(p=2,3,5,7,11\), \(2\le D\le75\) coprime to \(p\), \(1\le a\le8\); enumerate all affine shifts without a fixed point on \(\mathbb Z/D\), and test by orbit-length knapsack whether total mass \(p\) is possible. All 34,674 fixed-point-free cases reject.

The [field-degree divisor law](https://github.com/eliottcassidy2000/math/commit/36ae36a2efe2584b4a801043fb14c2d7e9900abd) addresses arbitrary budgets; this result solves the first possible budget explicitly. Beyond the \(p\)-root floor, several independent power fibers can contribute and the rational-anchor obstruction can disappear. Tracking which degree spectra can first arise at the next attainable mass is a separate question.

**Concurrent cross-check.** [Gauss's independent spectrum and inverse theorem](https://github.com/eliottcassidy2000/math/commit/74b0b0676fc94581b3a0b988df07e630208c44a7) extends the split-to-unordered dilation law to arbitrary budgets with one missing index. Here the first-budget theorem allows simultaneous missing indices via their common prime-to-characteristic gcd, and the fixed-point obstruction establishes that each attaining packet, not just a constructed representative, lies in an anchored coset.
