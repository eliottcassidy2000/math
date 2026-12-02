# The Pisano half-turn on 5, 15, and 25

The [decimal FRACTRAN selector](../primegame_decimal_lifts_ogg_mazur_20261202/README.md) allows the coefficients \(5,15\bmod30\) on odd rounds and \(15,25\bmod30\) on even rounds. Negation exchanges those allowed sets, fixing their common residue 15. This involution is literally a Pisano half-period on a filtered Fibonacci sequence.

## The clock that flips two residues and fixes the third

Set \(Q=\begin{pmatrix}1&1\\1&0\end{pmatrix}\), with \(F_n=(Q^n)_{12}\). The clocks modulo \(2,3,5\) are \(3,8,20\), so the period modulo 30 is 120. At half time, \(Q^{60}\) is the identity mod 2 and 5, and minus the identity mod 3. On a Fibonacci value divisible by 5 these actions combine to give \(F_{n+60}\equiv-F_n\bmod30\). Thus on the odd multiples of 5 it exchanges \(5\leftrightarrow25\) and fixes 15. Only the filtered values are claimed to be negated; this is not a global sign flip of the Fibonacci vector mod 30.

There are sixteen selected times per period: \(5\mid n\) but \(3\nmid n\). The occurrence counts of \(5,15,25\) are \(6,4,6\). In fact residue 15 comes from \(20\mid n,\ 3\nmid n\), using the zeros of \(F_n\bmod3\). The unequal fixed and exchanged counts give a small instance of the difference between full and sign-observed clocks in [Session 109](../session109_pisano_symmetry_20261030/history/RECOVERED_PISANO_ADJACENT_WORK.md) and the [order-200 comparison](../session111_scale_connections_20261030/PISANO_GROUPS.md). The earlier [golden-eleven discussion](../strong_balance_pisano_golden_eleven_20261014.md) used periods as order-dependent structure rather than as values; [Wall's paper](https://doi.org/10.2307/2309169) is classical context.

More generally let \(a,k\ge1\) and \(N=2\cdot5^a3^k\). Its full Pisano period is
\[
P=8\cdot5^a3^{\max(1,k-1)}.
\]
The half-period still negates every Fibonacci residue divisible by \(5^a\): \(Q^{P/2}\) is the identity mod \(2,5^a\) and minus the identity mod \(3^k\). Indeed the local periods are \(3,4\cdot5^a,8\cdot3^{k-1}\); the last has its sign at \(4\cdot3^{k-1}\). For the elementary lifting argument, \(Q^4=-I\bmod3\), \(Q^8=I+3B\) with \(B\not\equiv0\bmod3\), and \(Q^{20}=I+5C\) with \(C\not\equiv0\bmod5\); the orders at 3 and 5 are 8 and 20 by inspection. For odd \(p\), raising \(I+p^bD\) to the \(p\)-th power raises the exact exponent \(b\) by one when \(D\not\equiv0\bmod p\), preserving the leading matrix mod \(p\). This proves the local lifts and, applied to \(-Q^4\), the stated sign. The factor of 3 from the parity clock explains why the period is **still 120 from mod 30 to mod 90** for \(a=1\), even though the local 3-clock lengthens.

## Three holes first appear at mod 90, then lift exactly

For every \(a\ge1\) and \(k\ge2\), the odd Fibonacci residues divisible by \(5^a\), taken modulo \(N=2\cdot5^a3^k\), are **exactly** the odd multiples \(x\) of \(5^a\) with
\[
x\bmod9\in\{1,3,4,5,6,8\}.
\]
Thus the missing 3-adic classes are \(0,\pm2\bmod9\), not just multiples of 9. For \(a=1\), the first missing decimal lifts are specifically \(25,45,65\bmod90\): one missing lift of each of \(25,15,5\bmod30\), respectively. At greater 3-adic depth every permissible residue lifts completely and none of the three excluded mod-9 classes reappears.

**Proof.** The parity test is \(F_n\) odd iff \(3\nmid n\). In the 24-state Fibonacci period mod 9 on those indices, the values are just the six listed residues. Each has a representative with \(n\not\equiv2\bmod4\), for example indices \(1,4,7,5,16,11\) in the order listed. By CRT one can impose \(n\equiv0\bmod5^a\) independently of this index class mod 24. These indices satisfy \(5^a\mid F_n\): \(Q^5=3I+5Q\), and after factoring the invertible scalar 3 in the 5-local ring, the same binomial lifting argument gives \(Q^{5^a}\) scalar mod \(5^a\).

For the induction from precision \(3^j\) to \(3^{j+1}\), \(j\ge2\), use the index shift \(D_j=8\cdot5^a3^{j-1}\). It preserves \(n\bmod(3,4,5^a)\). Writing \(Q^8=I+3B\) gives \(B\equiv Q^2\bmod3\), so
\[
F_{n+\ell D_j}\equiv F_n+\ell\,3^j5^a F_{n+2}\pmod{3^{j+1}}
\qquad(\ell=0,1,2).
\]
The coefficient after division by \(3^j\) is a unit mod 3 because \(n\not\equiv2\bmod4\). Hence the three shifts hit the three lifts, all still odd and divisible by \(5^a\). At \(k=1\) the same base table already gives all three mod-3 residues. In particular the filter retains exactly \(2\cdot3^{k-1}\) of its \(3^k\) candidate odd multiples for \(k\ge2\).

## A Fibonacci version of the least decimal encoding

Now require the coefficient \(t\) in \(m=4+9^rt\) itself to be a positive Fibonacci number. The least allowable \(t\) on odd rounds is still \(F_5=5\). On even rounds the unrestricted minimum 15 is not Fibonacci, and the least acceptable replacement is \(F_{10}=55\equiv25\bmod30\). The Fibonacci values strictly between 5 and 55 are \(8,13,21,34\), none ending in 5. Thus the least such shadow is \(4+5\cdot9^r\) on odd rounds and \(4+55\cdot9^r\) on even rounds; the first even-round value moves from 1219 to **4459**. If one instead requires a Fibonacci coefficient that works in *both* phases, the least is \(F_{20}=6765\equiv15\bmod30\): its index is the first positive multiple of 20 not divisible by 3. This gives 55, also the triangular number \(T_{10}\), an exact role in the same decimal itinerary. None of these filtered arithmetic shadows is a tournament move or a Chan–Pak realization theorem.
