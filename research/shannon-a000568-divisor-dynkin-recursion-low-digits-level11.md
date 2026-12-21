# Read A000568 through cyclotomic Dynkin blocks and dyadic depth

Let T(n) be the number of unlabelled tournaments, [A000568](https://oeis.org/A000568). The classical Burnside enumeration is in [Moon, Topics on Tournaments, p.112](https://www.gutenberg.org/files/42833/42833-pdf.pdf#page=119) and already implemented in [the repository's exact Davis script](../04-computation/a000568_exact_burnside.py). Here we reorganize the count as an exact recursive rank register, derive low-bit theorems without enumerating the full odd-partition bank, and connect the level-11 newform to actual Frobenius-fixed orientations.

## 1. Dynkin divisor diagram

A permutation with an even cycle fixes no tournament (its half-turn reverses an edge). For an all-odd cycle type lambda with m_j cycles of length j, set c_d=sum_{d|j} m_j. Put k=c_1. The number of edge orbits, hence independent orientation bits, is
```
t(lambda)=binom(k,2)+sum_{odd d>1} (phi(d)/2) c_d^2.
```
Proof: ordinary fixed exponent is sum_j m_j(j-1)/2 plus one gcd per pair of cycles. Use gcd(i,j)=sum_{d|i,j} phi(d), subtract the diagonal, and cancel n=sum_j j m_j. Equivalently, the permutation module over Q has cyclotomic summands Q(zeta_d)^c_d. For the standard invariant symmetric form, the skew-adjoint commutant on the 1-eigenspace is an exterior square of dimension binom(k,2), the positive-root count of A_(k-1). For every conjugate pair of nonreal primitive dth-root eigenvalues, the two eigenspaces are dual under the form; commuting skew maps are determined by one arbitrary c_d by c_d matrix. Its c_d^2 dimensions are the full A_(c_d-1) root system plus the c_d Cartan/scalar directions, not just positive roots. There are phi(d)/2 pairs. This is a literal representation-theoretic identity, not a claim that the tournament itself is a Dynkin quiver. In characteristic two the independent edge-orbit bits still count fixed tournaments; no diagonalization in characteristic two is needed.

Appending one odd cycle of length j increases exactly c_d for d|j by one. The bit increment is
```
(j-1)/2 + sum_{d|j} phi(d)c_d.
```
Define F_n(y)=sum over odd partitions lambda of n of 2^t/z_lambda times product_d y_d^c_d. Then F_0=1, T(n)=F_n(1), and
```
n F_n(y) = sum_{odd j<=n} 2^((j-1)/2) * product_{d|j} y_d
          * F_(n-j)(y_d * 2^phi(d) for d|j, y_d otherwise).
```
The coefficient is obtained by marking one cycle, since sum_j j m_j=n. This is an exact rank-register recursion; no independent isomorphism test or enumeration of labelled tournaments occurs. The divisor register is also minimal for universal fixed-exponent updates: if all single-cycle extension increments at odd j<=R agree, Möbius inversion of the divisor sum gives c_d equality at every odd d<=R. Conversely these equalities suffice for all such increments, including after any sequence of allowed additions. For the Burnside weight itself we additionally retain its rational coefficient (including multiplicity denominators). There is no assertion that numerical scalar T(n) alone forecasts T(n+1), or that computing enormous exact integers is literally free.

## 2. Exact dyadic reading without enumerating all partitions

For odd n>=3,
```
v2 T(n)=(n-1)/2.
```
For odd n>=5 the next three bits obey
```
T(n)/2^((n-1)/2) = 1/n + 2/(n-2) + 4 C(n) (mod 8),
```
where C(n) counts strictly increasing triples of pairwise coprime positive odd numbers summing to n. In particular mod4 this is 3 for n=1 mod4 and 1 for n=3 mod4. All odd denominators in such congruences are interpreted as units.

For even n>=8 the normalized N=T(n)/2^(n/2) is integral. Its first three bits have a prime-factor expression:
```
if 4|n: N = (n-1)*phi(n)/2  (mod 8)
if n=2m, m odd: N = 3*phi(n)/2 - chi4(m)*product_{p|m}(1-chi4(p)) (mod 8)
in either case add 2*phi(n/3) when 3|n.
```
Here chi4(odd x)=+1 or -1 according to x mod4. In particular v2(N)=0 exactly when phi(n)/2 is odd, and v2(N)=1 exactly when phi(n)/2=2 mod4. Higher cancellation is genuinely sensitive to the full profile. For example n=40 and48 both have excess valuation6 although v2(phi(n))-1=3.

Proof of the dyadic cutoff: for k odd cycles, the gcd sum is >=binom(k,2) and v2(z_lambda)=sum v2(m_j!)<=k-1. Hence the contribution after normalization has valuation at least (k-1)(k-3)/2 for odd n, and k²/2-2k+1 for even n. For odd n only k=1 and3 can affect mod8 or16. The sole k=1 contribution is 1/n. In k=3, the repeated 1,1,n-2 contributes 2/(n-2); distinct pairwise coprime triples each contribute 4 mod8; repeated lengths >1 or noncoprime triples contribute 0 mod8. The one-cycle term is thus the unique odd term. For even n, k>=6 cannot affect mod128. For k=4 at n>=6 each contribution has normalized valuation>=3: if all lengths distinct the excess is>=4; one repeated part costs one denominator bit, two repeated different parts cost two but at least one is >=3 and adds at least two gcd bits; triple repeats cost one bit; four equal lengths >=3 add many gcd bits. Thus only k=2 reads the first three bits. For two unequal odd lengths a,b summing to n, normalized term 2^(gcd(a,b)-1)/(ab). Equality includes an additional factorial 2; at n>=8 it is invisible mod8. Gcd1 gives 1/(ab), gcd3 gives 4/(ab), larger gcds vanish. For 4|n, a*b=a*n-a²=n-1 mod8 (odd squares=1 mod8). For n=2m with m odd the inverse of a*b mod8 is 3-2*chi4(m)*chi4(a), since a,b have the same residue mod4. Sum over the coprime pairs, then double the chi4 sum by identifying a,b. Inclusion-exclusion over d|m gives sum_{1<=a<n,gcd(a,n)=1} chi4(a)=product_{p|m}(1-chi4(p)), because each odd residual range up to 2m/d has alternating sum 1. The gcd3 pairs contribute 4*phi(n/3)/2. This proves the formulas.

In general to read r normalized low bits, only O(sqrt(r)) cycles can contribute, independent of n. In particular every even n>=4 has its normalized residue modulo128 determined by the two- and four-cycle diagrams. Here are exact examples:
```
n     k=2 mod128   k=4 mod128   total
16      76          120          68
24      84           88          44
32      24           48          72
34     120            0         120
40       8           56          64
48      40           24          64
60      56           48         104
64      48           24          72
80      16           16          32
96      80           24         104
128     96           96          64
```
Thus the first exceptional cancellations at 40 and48 (verified n<=60 against exact Burnside) are visible from just two diagram sizes, not all 1113 and2910 odd partitions. This is an exact scalable low-digit reading theorem. Higher digits still require deeper diagrams.

## 3. The level-11 Frobenius clock becomes a literal tournament rank diagram

Use [the earlier level-11 newform/55 tower dossier](../05-knowledge/results/micro_macro_descent_atlas_20261205/LEVEL-11-FROBENIUS-AND-THE-FIFTY-FIVE-TOWER.md) for E:y²+y=x³-x². At prime 7 its trace is -2; its characteristic polynomial x²+2x+7 has eigenvalues 4,25 on E[31], orders 5,3. The odd-order Frobenius permutation on the 961 torsion points has cycle multiplicities 1^1,3^10,5^6,15^60. The four divisor registers are (c1,c3,c5,c15)=(77,70,66,60). Hence exactly 30938 independent fixed-tournament arc bits. Cubing gives 31 fixed points and 186 five-cycles, t=92628; the fifth power gives 31 fixed points and 310 three-cycles, t=154070; the fifteenth gives 461280 bits. The number of tournaments on this fixed named point set modulo cyclic Frobenius (NOT S_961) is therefore
```
(2^461280 + 8*2^30938 + 4*2^92628 + 2*2^154070)/15 .
```
The same newform at E[11] has distinct eigenvalues 3,6 modulo 11, orders 5,10. Frobenius itself fixes no tournament; squaring gives one fixed point and 24 five-cycles, hence binom(25,2)+2*24²=1452 arc bits. The full cyclic order10 quotient count is (2^7260+4*2^1452)/10; odd powers have even cycles and contribute zero. These are exact newform-to-tournament symmetry calculations, not a modular form expression for the entire A000568 sequence.

The number-theoretic shelf c_d is the same multiplicity of cyclotomic character directions as in rational elliptic group-algebra tensor rank; the newform trace identifies the characteristic polynomial, while actual Frobenius orbit types supply the extra marks. This is where the prior finite-tensor information geometry and the Dynkin diagram meet the Burnside count.
