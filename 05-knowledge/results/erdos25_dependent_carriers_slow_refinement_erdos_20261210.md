# Erdős #25: dependent sparse carriers and slow congruence refinements

**PROVED, restricted.** Sparse delayed addresses converge in total variation to their actual Haar law even for arbitrarily overlapping composite moduli. The relevant interior is in the profinite integer, not necessarily the topology of the bit address. A slow refinement lemma produces distinct-modulus activated unions with the desired **ordinary natural density**. It also gives a density-preserving refinement inside an arbitrary existing activated union; it does not prove that the original union itself has a logarithmic density. See [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25).

## 1. Sparse labels need no coprimality

Let \(q_j\ge2\) be integers, \(A_j\) sets of residues modulo \(q_j\), and \(\sum_j |A_j|/q_j<\infty\). For \(z\in\widehat{\mathbb Z}\), let \(b_j(z)=1_{z\bmod q_j\in A_j}\). On the positive integers use the delayed address \(b_j^+(n)=1_{n\ge q_j}b_j(n)\). Write \(\beta\) for the true joint law of \(b\) under Haar measure \(\mu\), with no claim of independence. Both addresses have finite support almost surely in their respective models (for \(b^+(n)\) this holds at every \(n\)). In the degenerate case of infinitely many repeated moduli, the budget permits only finitely many nonempty labels with modulus at most \(n\).

For uniform \(n\le X\), truncating \(b^+\) after the first \(k\) coordinates costs at most \(\tau_k=\sum_{j>k}|A_j|/q_j\) in total variation: an individual delayed residue contributes at most \(\lfloor X/q_j\rfloor\) integers. The Haar truncation costs at most the same \(\tau_k\). For the first \(k\) coordinates compare residues over one period \(P_k=\operatorname{lcm}(q_1,\ldots,q_k)\), not independent CRT marginals. The finite activation errors affect at most \(\sum_{j\le k}|A_j|\) integers. Thus the delayed full law differs from \(\beta\) by at most
\[
\frac{P_k+\sum_{j\le k}|A_j|}{X}+2\tau_k.
\tag{1}
\]
The same argument applies to the **joint** readout of \(b^+(n)\) and \(n\bmod m\) for any fixed \(m\), simply using \(\operatorname{lcm}(m,P_k)\) as the period. This extends the [pairwise-coprime sparse label comparison](erdos25_early_label_exact_obstruction_20261210.md), allowing unrestricted overlap.

The raw total-variation error is still \(|E\cap[1,X]|/X+o(1)\) where \(E=\bigcup_j(A_j\setminus\{0\})\) uses the positive canonical representatives. For the upper bound couple raw and delayed addresses on the same integer and use (1). For the lower bound test for a nonzero bit beyond \(k\): its Haar probability is at most \(\tau_k\), while the raw integer probability is at least \(|E\cap[1,X]|/X-\sum_{j\le k}|A_j|/X\). Send \(X\) to infinity in the error terms for fixed \(k\), then send \(k\) to infinity. This is an error formula even when the early set has no density.

## 2. A slow refinement lemma

**Lemma.** Let \(G_i\) be any countable sequence of single congruence gates with Haar open union \(O\). If a set \(C\subseteq\mathbb N\) satisfies \(d(G_i\setminus C)=0\) on the integers for every gate, there is a union \(V\) of one-residue rules with all moduli distinct and ordinary clocks equal to their moduli, such that:
* its unactivated Haar union is \(O\) modulo Haar null sets;
* \(d(V)=\mu(O)\) and \(d(V\setminus C)=0\);
* each new rule is a refinement of its parent gate. If a gate is eventually contained in \(C\), its refinements can be chosen literally inside \(C\). Any prescribed finite minimum clock for each gate can also be respected.

For a finite family use the same proof with a finite prefix once the gate list is exhausted. For an infinite family, choose strictly increasing integer thresholds \(T_i\) tending to infinity. Choose \(T_i\ge 2^i\operatorname{lcm}(m_1,\ldots,m_i)\), where \(m_i\) are the gate moduli. Also arrange
\[
 |(G_i\setminus C)\cap[1,X]|/X\le 2^{-i}\qquad(X\ge T_i).
\]
When a gate is eventually inside \(C\) increase its threshold beyond all exceptions. Choose one integer anchor \(e_i\) in each gate. Interleave the gate requests so each is visited infinitely often. At a visit to gate \(i\), choose finitely many fresh primes \(p\) not dividing \(m_i\), with \(m_i p\ge T_i\), avoiding all previously used rule moduli, and with reciprocal sum at least one. Insert \(n\equiv e_i\bmod m_i p\) with ordinary clock \(m_i p\). At each finite step only finitely many primes are forbidden and the prime reciprocal sum diverges. No reserve of primes disjoint from the *entire* carrier is required. Inside a fixed gate its selected prime tests are independent under Haar measure, and their total reciprocal sum is infinite. Hence the refinements cover almost all of every gate.

At height \(X\), if \(T_i\le X<T_{i+1}\), only gates through \(i\) can contribute. Their periodic union has density \(\le\mu(O)\), with counting error divided by \(X\) at most \(2^{-i}\). Finite prefixes of the **refined rules** give the lower bound \(\mu(O)\). For leakage into \(C^c\), a finite initial list of gates has zero leakage density, and the later gates are bounded uniformly by the summable threshold charges. This gives the asserted zero leakage. Removing any finite set of refined rules does not change the result: the divergent family remains in each gate and all upper bounds still apply.

In particular **every activated congruence union contains a refined congruence union of ordinary density equal to its finite-prefix Haar limit**. Just use its original rules as the gates and respect their original clocks. Any discrepancy in the original union lies in the excess outside such a refinement; this construction does not bound that excess. The distinction matters because increasing a modulus by refinement can delay its first active hit.

## 3. The safe profinite interior of a dependent selector

Given any selector \(S\) of finite-support addresses, let \(C=\{n:b^+(n)\in S\}\) and \(D=\{z:b(z)\in S\}\). Equation (1) gives \(d(C)=\mu(D)\). Define \(O_D\) as the union of all single congruence cylinders \(G\) in the profinite integers such that \(\mu(G\setminus D)=0\). This open set is contained in \(D\) modulo null sets, because there are only countably many cylinders.

The largest possible *finite-prefix periodic Haar limit* of an activated rule union \(U\) with \(d(U\setminus C)=0\) is exactly \(\mu(O_D)\), and that value is attained by a union with ordinary natural density \(\mu(O_D)\). For the upper bound, each rule's congruence cylinder \(G\) has \(\mu(G\setminus D)=0\) by the joint version of (1): if not, even the single activated rule would leak with positive density. Thus all of its Haar union lies in \(O_D\). For attainment, use all safe cylinders as gates in the slow refinement lemma, with \(C\) as its set. This is **not** a bound for the upper density of an arbitrary \(U\) whose Haar limit may be smaller than its upper density.

Consequently there is a union of distinct-modulus activated rules with Haar measure \(\mu(D)\), natural density \(\mu(D)\), and natural-null symmetric difference from \(C\), exactly when \(D\) equals \(O_D\) almost everywhere. For a relatively open selector in the address space, the usual finite-bit cylinders provide safe gates which are eventually inside the delayed selector literally: lift the finite bit requirements to explicit residues modulo the least common multiple of their moduli. The refinement then attains **literal** containment as well, even if the carrier uses every prime.

Conversely, literal saturation is possible even for a selector that is not relatively open in the support of the address law. Take \(q_j=2^{j+1}\), \(A_j=\{1+2^j\}\) for \(j\ge1\). The bits partition the odd 2-adic integers other than 1 according to \(v_2(z-1)\). Every one-bit address has positive mass and the all-zero address has mass \(1/2\). The zero address alone is not relatively open: every finite zero prefix still permits arbitrarily late one-bit addresses. Nevertheless the gate \(n\equiv0\bmod2\) has only zero addresses, even with activation, and its activated congruence rule saturates the carrier of all-zero addresses with ordinary density \(1/2\). Apart from the even integers, that carrier contains only 1 and the suppressed early representatives \(1+2^j\). This shows why the dependent problem requires the topology of the actual profinite input, rather than using the relative bit interior from the independent-prime case.
