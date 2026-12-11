# The prime-dependency graph has independent incoming weights at every fixed finite bank

Euler's ramified cubic comparison assigns the directed weight
\(w(q,p)=v_p(\mathrm{ord}_q(-2))\) to a possible edge from \(q\) down
to \(p\), for odd primes \(q\ne p\). Here is its exact finite-bank
distribution, including the zero weights. It concerns the arrows,
not the separate Wieferich self-terms in the Smith factors.

**Theorem.** Fix any finite set \(S\) of odd primes. As \(q\) ranges
over primes, the variables \(w(q,p)\), \(p\in S\), have a joint
natural density law and are independent in that law. For a given \(p\),
\[
 \Pr(w=0)=1-\frac{p}{p^2-1},\qquad
 \Pr(w=k)=\frac{p^{1-k}}{p+1}\quad(k\ge1).
\]
In particular every prescribed finite weighted row (including any
absent arrows) occurs at infinitely many new primes. By adding
vertices in increasing order, every finite directed acyclic graph
with positive integral edge weights occurs as an induced graph
on some bank of odd primes: choose a topological order in which all
edges point from later to earlier vertices, and program each new row.

**Proof.** First prescribe actual \(j_p=v_p(q-1)\) for each \(p\in S\).
Put \(A=\mathbb Q(\zeta_m)\) with
\(m=\prod_{p\in S}p^{j_p+1}\). For \(j_p\ge1\), the splitting field
\(A((-2)^{1/p^{j_p}})/A\) is cyclic of degree \(p^{j_p}\).
Indeed \(A\) contains the needed roots of unity, and \(-2\) is
not a \(p\)-th power in \(A\). If it were, the real \(p\)-th root
would be in \(A\) as well; its field has degree \(p\) by Eisenstein
at 2 and is not Galois (it is real and lacks the nonreal roots).
Every subfield of the abelian extension \(A/\mathbb Q\) is Galois.
Kummer theory now gives the asserted degree: a proper subgroup of
the cyclic group of \(p^{j_p}\)-th roots would fix the \(p\)-th
root. The extensions over \(A\) for the different \(p\)'s are
linearly disjoint because they are Galois and their degrees are
powers of distinct primes.

Fix a residue class \(q\bmod m\) with the prescribed valuations,
thus fixing the Frobenius on \(A\). Since \(q\equiv1\bmod p^{j_p}\),
the Frobenius actions on the \(p^{j_p}\)-root labels are translations,
uniform in their independent cyclic groups by Chebotarev. In detail,
the subset of a fiber with any specified tuple of translation
orders is stable under conjugacy (conjugation multiplies each
translation by a unit); the Chebotarev density is exactly the
fraction of the fiber. These translation orders are precisely
\(p^{w(q,p)}\). To see this by reduction, the Frobenius ratio of a
radical to itself is the residue \((-2)^{(q-1)/p^{j_p}}\);
raising to \((q-1)/p^{j_p}\) removes exactly the prime-to-\(p\)
part of its order. Hence for \(0\le k\le j_p\) the conditional
probability of weight \(k\) is \(\varphi(p^k)/p^{j_p}\), with
\(\varphi(1)=1\). At \(j_p=0\) the weight is zero.

The residue constraints on the \(j_p\)'s are independent by CRT;
for one prime the density of \(j_p=j\ge1\) is \(p^{-j}\).
For \(k\ge1\) summing over \(j\ge k\) gives
\(\varphi(p^k)\sum_{j\ge k}p^{-2j}=p^{1-k}/(p+1)\).
To exchange the infinite sum with natural density, discard
\(q\equiv1\bmod p^J\) for any \(p\in S\); the discarded upper
density is at most \(\sum_{p\in S}1/\varphi(p^J)\), tending to zero.
The limiting finite-dimensional law is therefore the product
of the displayed marginals. This places no condition on
\(v_q((-2)^{\mathrm{ord}_q(-2)}-1)\) at the newly chosen prime.

## Over a reciprocity tournament

Euler notes that the additional sign \(\epsilon_p=(q/p)\) can be kept
in the same density law: a positive weight forces \(\epsilon_p=+1\),
and conditional on this sign the positive densities double. On the
negative sheet the weight is zero. The pairs are independent by
retaining the residue conditions before averaging in the proof.
A zero weight is possible with either sign; even on the positive
sheet, a nonidentity square residue works for \(p\ge5\), and for
\(p=3\) one uses the identity translation in the Kummer fiber.
All these statements continue to hold relative to \(q\equiv3\bmod4\):
adjoin \(\zeta_4\) to the abelian base, with no effect on the odd
Kummer degrees, and apply CRT to its cyclotomic coordinate.

Consequently **any finite tournament with any prescribed acyclic
subset of its edges carrying positive integer weights** is
realized jointly. Choose all primes \(3\bmod4\) and orient \(q\to
p\) when \((q/p)=1\); quadratic reciprocity gives exactly one
orientation on each pair. Pick an order of the vertices with the
prescribed acyclic arrows pointing down in that order. At each new
prime use a positive weight with its required residue sign, or
zero with whichever sign completes the specified tournament.
Each set of choices has positive density by the joint law. The
acyclic restriction on positive arrows is also necessary: each
requires \(p\mid q-1\), hence points to a numerically smaller prime.
This identifies exactly which weighted dependency patterns can
sit inside the reciprocal tournament, without prescribing the
separate within-prime Wieferich marks.
