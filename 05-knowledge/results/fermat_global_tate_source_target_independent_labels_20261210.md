# Global three-isogeny models program marked source and target Tate labels independently

Consider \(E_B:y^2+xy+By=x^3\), \(B>0\) squarefree and prime to \(6\), and \(D=1-27B\). [Nemenyi's rank-saturation theorem](https://github.com/eliottcassidy2000/math/blob/9ab79426731dfb4f28db360d2b68d15f032f442b/05-knowledge/results/bsd_three_isogeny_cubic_residue_rank_saturation_20261210.md) programs cubic-residue rows at prescribed primes \(\ell\mid D\). These are **target** primes of the isogeny chart, not **source** primes \(q_i\mid B\). Here source Tate clocks, marked target rows, and marked target Tate labels can all be prescribed simultaneously and independently, except for the forced row sum at each target.

## 1. The exact local Tate readings

Let \(q_{\mathrm{Tate}}(E_B;v)\) be the Tate uniformizer at a split multiplicative place \(v\ne3\); write brackets for its class in the pro-three completion of \(\mathbf Q_v^\times\). The identities \(\Delta=B^3D\), \(c_4=1-24B\), and \(q_{\mathrm{Tate}}/j^{-1}\in1+v\mathbf Z_v\) from the [Tate \(j\)-series and its inverse](https://math.mit.edu/~hao_peng/skyscraper.pdf#page=1913) yield
\[
 [q_{\mathrm{Tate}}(E_B;q_i)]=[B^3],\qquad
 [q_{\mathrm{Tate}}(E_B;\ell)]=[D/27]\quad(\ell\mid D,\ \ell\equiv1\bmod3).
\]
At the source prime the node has tangent lines \(y=0\) and \(y=-x\); the residue of \(D/c_4^3\) is 1. At a marked target, \(B\equiv1/27\), \(c_4\equiv1/9\), so the residue of \(B^3/c_4^3\) is \(1/27\). In both cases the omitted factors are principal units, uniquely \(3\)-divisible at all powers because \(v\ne3\). The monodromy depths are 3 at a source and \(v_\ell(D)\) at a target. The normalized Vélu quotient \(E'_B\) in Nemenyi's note has the reverse local period classes: \([B]\) at a source, \([(D/27)^3]\) at a split target, from \(\Delta'=BD^3\), \(c_4'=1+216B\). These claims concern Kummer classes, not literal equality of the chosen periods.

In particular if \(j\ne i\), the relative source period label between \(E_B\) and \(E_{B/q_j}\) at \(q_i\) is the pure unit \([q_j^3]\); both curves have the same local depth 3 at \(q_i\). For \(k\ge1\), if \(v_3(q_i-1)=k+1\), this difference in the marked \(3^{k+1}\)-Kummer label reads exactly the \(3^k\)-th power-residue character of \(q_j\) at \(q_i\): raising to the third power on the cyclic residue units of depth \(k+1\) shifts one digit, retaining the first \(k\). This is a marked comparison using the same uniformizer and a chosen residue root of unity; it does not identify unmarked polarized isomorphism orbits.

## 2. Independent prescription

**Theorem.** Fix \(s\ge2\), a precision \(k\ge1\), and any \(s\times s\) off-diagonal matrix with entries in \(\mathbf Z/3^k\). Fix distinct target primes \(\ell\equiv1\bmod3\), each with integers \(d_\ell\ge1\), prescribed unit \(u_\ell\in\mathbf F_\ell^\times\), and prescribed cubic row of length \(s\) with sum zero. There are infinitely many ordered tuples of distinct source primes \(q_i>3\) with \(v_3(q_i-1)=k+1\), and choices of compatible roots-of-unity marks at the source primes, such that:

1. Every directed source character \(q_j^{(q_i-1)/3^k}\) for \(i\ne j\) has the specified exponent. Equivalently these are the relative source Tate readings just described.
2. Each \(\ell\) divides \(D\) to exact order \(d_\ell\), with marked normalized target Tate unit \(u_\ell\), and its cubic row is the prescribed one.

More generally, at a target where \(3^h\mid\ell-1\) one can prescribe \(3^h\)-power residue rows, with their sum required to be the exponent of \(27^{-1}\), not necessarily zero when \(h>1\).

### Target congruences

At a target first require
\[
  D\equiv 27\ell^{d_\ell}u_\ell\pmod{\ell^{d_\ell+1}},
\]
which selects a unit class for \(B\) and gives its stated local Tate unit. Choose units for the first \(s-1\) primes at that modulus in their specified character classes, then choose the last by dividing the required product by the first \(s-1\). The required \(B\) reduces to \(27^{-1}\), so the last residue has exactly the prescribed character, including the higher-power version. These are ordinary coprime congruences on each \(q_i\).

### Two directions at each source pair

Let \(m=3^k\), \(F=\mathbf Q(\mu_{3m})\), and mark the reductions of the primitive roots of unity by chosen primes over each \(q_i\). Suppose \(q_1,\ldots,q_j\) are already chosen. The characters of the next rational prime at these old primes can be prescribed by CRT congruences modulo the \(q_i\), along with the target congruences just constructed and
\[
 q_{j+1}\equiv1+3m\pmod{9m},
\]
giving exact \(v_3(q_{j+1}-1)=k+1\). These conditions define an automorphism of a cyclotomic extension \(A/\mathbf Q\) containing \(F\), fixing \(F\). For the characters of the old primes at the new prime, use the Kummer extension \(K=F(q_1^{1/m},\ldots,q_j^{1/m})\). The \(q_i\) are independent modulo \(m\)-th powers by valuation at the distinct, unramified primes above them, so its Galois group over \(F\) is the full \((\mathbf Z/m)^j\).

The choices are independent. \(K/\mathbf Q\) is Galois, and complex conjugation acts by inversion on its Kummer group; since \(m\) is odd every element of the Kummer group is a commutator. Thus the maximal abelian subfield of \(K/\mathbf Q\) is \(F\), and \(A\cap K=F\). The desired Frobenius elements combine over \(F\) and the [Chebotarev density theorem](https://pub.math.leidenuniv.nl/~lenstrahw/PUBLICATIONS/1996d/cheb.pdf) gives infinitely many rational primes in the combined conjugacy class. Choose a prime above the new rational prime with the specified representative of Frobenius to fix its root-of-unity mark. Reduction of \(q_i^{1/m}\) shows that the prescribed Kummer action equals the desired incoming character. Induct; varying the last prime gives infinitely many tuples.

Thus arbitrary directed source comparison data do not conflict with the same global target Tate data, even though the marked target cubic rows can change. If the cubic targets have rank \(s-1\), Nemenyi's saturation still pins the same rank-plus-three-Sha expression in terms of the actual \(t\); extra unmarked primes only affect \(t\). With nonsaturated rows no claim about the final Selmer rank follows. In particular a marked target Tate label alone does not recover the individual row entries.

## 3. Small asymmetric control

For \(k=1\), take \(q_1=2719\), \(q_2=15787\), \(B=42924853\), and \(\ell=7\). Both sources have exact \(v_3(q_i-1)=2\). At \(q_1\), \(q_2^{(q_1-1)/3}=1453\bmod q_1\), a nontrivial cube-root of unity; at \(q_2\), \(q_1^{(q_2-1)/3}=1\bmod q_2\). With the target generator \(2\bmod7\), the cubic row is \((1,2)\). Also \(D=-1158971030\) has \(v_7(D)=2\) and \(D/(27\cdot7^2)\equiv2\bmod7\), giving target depth two and nontrivial prescribed Tate unit. The two directed source clocks are genuinely different even with these fixed target readings.
