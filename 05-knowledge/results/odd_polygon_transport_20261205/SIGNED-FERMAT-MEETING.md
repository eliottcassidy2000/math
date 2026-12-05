# Overnight pass 2: consecutive Fermat starts really do meet

This follows the [Fermat and signed polygon comparison](README.md), the [word-level retreat guard](../collatz_full_row_retreat_certificate_20261205/README.md), and the separation of real primality from the [aliquot sandwich](../aliquot20_fermat_mersenne_sandwich_20261205/README.md). All arrows below are in directed functional graphs or their rational extensions. The [replay](signed-fermats-replay.js) checks exact valuations, both rational polygons, and actual integer shadows with BigInt.

## 1. An exact meeting of the two signed trees

Use accelerated odd-to-odd arrows \(C_e(x)=(3x+e)/2^{v_2(3x+e)}\) and put \(a=1\) on \(e=-1\), \(a=2\) on \(e=+1\). Thus \(2^a=3+e\) on either sheet. When the prescribed division is \(2^a\), the coordinate \(x-1\) changes by a factor \(3/2^a\). The branch with division \(2^{a+1}\) applies the same map and then halves its value in the original \(x\)-coordinate.

For any \(k\ge1\) and positive \(u\equiv 3^k\bmod4\), both starts
\[
x_-=1+u\,2^k,\qquad x_+=1+u\,4^k
\]
reach the **same label**
\[
Y=\frac{1+u3^k}{2}
\]
after exactly the prescribed \(k\) odd steps, with minus word \(1^{k-1}2\) and plus word \(2^{k-1}3\) respectively. These are reduced branches, not formal arrows: at time \(j<k\) the state is \(1+u3^j2^{a(k-j)}\), hence odd. The last affine numerator, after dividing by \(2^a\), is \(1+u3^k\equiv2\bmod4\), giving exactly the extra halving. Conversely a positive integral start following either of these words is in the corresponding displayed progression with \(u\equiv3^k\bmod4\). To see this, its odd endpoint implies that the numerator \(1+(3/2^a)^k(x-1)\) is an integer of valuation one; thus \(x-1\) is divisible by \(2^{ak}\), and testing that valuation gives the congruence. The two endpoint sets are identical at each \(k\), and their least positive starts use \(u=1\) for even \(k\), \(u=3\) for odd \(k\).

In particular, for \(k=2^j\) and \(j\ge1\), take \(u=1\). These starts are **consecutive Fermat numbers** \(F_j\) on the minus sheet and \(F_{j+1}\) on the plus sheet. Their target \(Y_j=(1+3^{2^j})/2\) requires no Fermat primality condition.

| \(j\) | minus start | plus start | common target |
|---|---:|---:|---:|
| 1 | 5 | 17 | 5 |
| 2 | 17 | 257 | 41 |
| 3 | 257 | 65,537 | 3,281 |
| 4 | 65,537 | 4,294,967,297 | 21,523,361 |

In the first row the minus path is the \(5\to7\to5\) polygon while the plus path is \(17\to13\to5\). In the second row the paths are \(17\to25\to37\to55\to41\) and \(257\to193\to145\to109\to41\). This connects the familiar signed roots to a Fermat relationship without identifying their subsequent dynamics. At \(k=3\), the least anchors are instead \(25\) and \(193\); they also meet at \(41\).

The targets themselves obey the earlier square-summand staircase exactly:
\[
Y_{j+1}=Y_j^2+(Y_j-1)^2.
\]
Thus the next shared target is the hypotenuse of the primitive triangle with Euclidean parameters \(Y_j,Y_j-1\), odd leg \(2Y_j-1=3^{2^j}\) and even leg \(Y_{j+1}-1\). This is the consecutive-leg/hypotenuse family also containing \((7,24,25)\). It does not imply primality of the target or an unrestricted selector for tournament counts.

## 2. Every finite odd panel collection admits arbitrarily long false polygons

For the two particular words, put \(r=2^a\), \(P=3^k\) and \(Q=2r^k\). The return map in \(x-1\) is
\[
x_{\rm out}-1=\frac{P}{Q}(x-1)-\frac12.
\]
For \(k\ge3\), let \(D=|Q-P|\). The unique rational return starts at \(q=N/D\), where \(N=D+r^k\) on minus and \(N=D-r^k\) on plus. In both cases \(D>1\) is odd and \(\gcd(N,D)=1\). On minus \(1<q<2\), while on plus \(0<q<1\). Its values until the return are \(1\pm 3^j r^{k-j}/D\) for \(0\le j<k\), with plus in this expression on the minus dynamical sheet. Each value is an odd numerator over the odd denominator \(D\). The formula proves every valuation exactly, including the final extra factor two. These values are distinct before the return, so each is a primitive rational \(k\)-gon, not an integer polygon.

For any finite set of odd panel moduli let \(M\) be their least common multiple. Take \(k\) an arbitrarily large multiple of the orders of \(2\) and \(3\) modulo the part of \(M\) coprime to \(3\). On that part \(Q-P\equiv1\), and on the \(3\)-part it is a unit because \(Q\) is a power of two. Thus \(D\) is a unit modulo every panel, and the whole rational polygon reduces to a labelled modular return on all of them. It is still nonintegral. This strengthens the single prior example to a two-sheet obstruction for every finite choice of odd panels, with unbounded primitive word lengths.

In fact \(k=3\) gives **odd polygons on both sheets that pass every Fermat panel**, not only a finite selection:
\[
C_-:\quad (19,23,29)/11,\qquad C_+:\quad (37,53,65)/101.
\]
For any \(p\mid F_n\), the order of \(2\bmod p\) is exactly \(2^{n+1}\). Modulo 11 a power-of-two order would divide 2, which it does not. Modulo 101 it would divide 4, which it does not. Thus no Fermat modulus detects either missing denominator. This is a counterexample to a return test, not to either integer Collatz problem.

## 3. What the missing absolute-height check buys

Fix \(k\ge3\) and the corresponding rational \(q=N/D\). For an odd positive integer \(x\), the next \(L\) copies of the same word are legal **iff**
\[
Dx\equiv N\pmod{2Q^L}.
\]
Indeed, after each prefix the difference from the rational trajectory is the initial difference multiplied by that prefix's power of \(3\) divided by its prescribed power of \(2\). Legality implies that the final difference is 2-adically even (both endpoints are odd), giving necessity. Conversely the initial congruence makes every prefix difference even in the 2-adic valuation, which forces every next branch. If \(D\) is coprime to \(M\), the stronger congruence modulo \(2MQ^L\) also preserves the rational residues at every intermediate step, by division by powers of two.

Every such positive integer \(x\) is above \(q\). This is automatic on plus; on minus \(1<q<2\) and \(x=1\) fails the branch congruence. Hence
\[
x-q\ge\frac{2Q^L}{D},\qquad
x_{\rm out}^{(L)}-q=\left(\frac{P}{Q}\right)^L(x-q)\ge\frac{2P^L}{D}.
\]
For shadows constrained to match the full odd reading \(Dx\equiv N\bmod M\), both lower bounds gain the factor \(M\). The height therefore has to grow exponentially with the number of repeated observed returns, even on the plus sheet where the affine return contracts. No fixed positive integer can shadow this counterfeit indefinitely. This furnishes an absolute-height test against mistaking arbitrarily deep finite modular repetitions for an integer return or a bounded orbit. It does not say all other words retreat or exclude divergence. For comparison with general stopping results see [Lagarias](https://web.williams.edu/Mathematics/sjmiller/public_html/355Sp24/addcomments/Lagarias_3x%2B1AndItsGeneralizations.pdf) and [Tao](https://arxiv.org/abs/1909.03562).

For the final pass, the corresponding Chan–Pak question is whether a shared *target* can be built along two exact routes using the [single-seam polynomial](README.md), not whether the right residues alone recur.
