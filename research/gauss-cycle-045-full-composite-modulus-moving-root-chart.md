# Full composite-modulus moving-root chart reachability

Cycle 60/223, 000045 (source protocol excluded; manifest title only). Complete the [simultaneous scalar/odd-chart gluing](https://github.com/eliottcassidy2000/math/commit/cbcb18d9ccd776c3aaad1734df59309b0a0b4b1c) to ALL states. The earlier repository had [all odd moduli](https://github.com/eliottcassidy2000/math/commit/42339323589d249ade7c186ea0aef7d2fbd93834), [pure dyadic reachability and one factor of two](https://github.com/eliottcassidy2000/math/commit/f061f8702c7952610ceddcd4db558b050169e650).

## Theorem
For every even modulus D=2^a m with a≥1, m odd, finite actual positive words from the singleton in the moving-root grammar P,K,M reach exactly the parity-compatible union:
P chart e=0,u even; K chart e=g,u odd; M chart u=h+g−e; in every chart h,g odd.
Its size is D²(D−1)/2. Constructive witness length O(m³+a²+a ord_m(2)) (order=1 when m=1). For odd D use the existing theorem, union size 3D³−3D²+D. This seals the mixed-modulus gap for the entire specified register, not merely Hamiltonian count.

## 1. Input register and two-stage lifting
Use the old operations P:(h,0,2u,g), K:(h−e+u,g,2u−g,g), M:(h−e+u,h−e,h+u,h). In K coordinates (c,x,g)=(h−u+g,u−g,g), c,g odd and x even. The preceding theorem realizes any full K chart modulo m and prescribed odd h modulo 2^a, with x=0 there.
Chronological MPK from a K-state sends
         g'=h, x'=2h+4u, c'=h−u−g.
As a map of K charts it is invertible modulo every odd m (det magnitude4), with inverse
h=g', u=(x'−2g')/4, g=h−u−c'.
Crucially its dyadic output g' is exactly the incoming h, and v₂(x')=1. Thus the scalar compiler can prepare any odd target g on the dyadic shore while pre-solving all odd-modulus coordinates.

## 2. Actual arbitrary x suffix
For r≥1 let E_r=P^r K, and put E_0=K. On K, for r≥1,
x' = 2^(r+1)x+(2^(r+1)−2)g,
c' = c+(1−2^r)x+(2−2^r)g.
For r=0, x'=2x,c'=c. Every E_r keeps g and is invertible modulo m. Since g is odd, modulo 2^(a−1) put y=x/(2g). The unified update is y' = 2^(r+1)y+2^r−1: append precisely a zero followed by r ones to the binary register. Starting x=0, represent the desired y by a binary word of length a−1, prepend a zero, and parse into blocks 0·1^r. This is a literal suffix of total length at most a (empty suffix also works for a=1). It sets the desired x even residue exactly. Its shift in c is determined entirely by initial x=0 and g, since all such operations are c translations independent of c. Denote that computable shift by b.

## 3. Complete K chart
Given a desired final K chart modulo both shores, reserve, in order after MPK: (i) the bit-by-bit c compiler from the previous pass, (ii) a K power killing x modulo 2^a, (iii) the fixed x suffix above. The branch pairs of (i) have a common invertible odd-modulus action, and all three steps preserve g. Invert their common map modulo m to obtain the desired odd state immediately after MPK. Invert MPK to specify the full odd prestate. Its h residue modulo m agrees necessarily with the final g residue. Invoke the previous scalar compiler to realize that prestate with h modulo 2^a equal to the desired g. Execute MPK. Now g is correct on both shores and v₂(x)=1. Program c modulo 2^a to desired c minus b, using the period-equivalent branch options; kill x by the reserved K power. Perform the suffix. All three final coordinates are correct at both shores. Every inverse was only used to specify a residue for the constructive supplying state; actual operations are positive words.

## 4. Remaining charts
For a target on P choose r=v₂(u) if nonzero modulo 2^a, r=a if zero; choose an odd K-chart u precursor with 2^r u_pre=u mod2^a, and invert 2^r modulo m; leave h,g unchanged. Follow the K reacher by P^r.
For a target in M with e even use one M from a K-state: h_old=g_new, g_old=g_new−e_new, u_old=h_new−e_new, all odd. If e is odd, first invert M on the M-chart (in coordinates h,g,d=g−e the matrix has determinant1 and switches e parity while preserving odd h,g); its preimage now has e even. Then append the extra M.
Necessity is the elementary preservation of the union and h,g odd. For even D, P and K disjoint each size D³/8; M size D³/4; P∩M and K∩M each D²/4. This gives D²(D−1)/2.

## Replay
Direct modular compiler tests: 3,600 random full K-state targets across m∈{1,3,5,7,9,15}, a=1,…,6, using BFS only for the odd supplying state and the exact positive-word formula for the mixed steps. All passed. Independent BFS of the whole grammar on the tested even moduli gives these exact union cardinalities:
[[2,2],[4,24],[6,90],[8,224],[10,450],[12,792],[18,2754],[20,3800],[24,6624],[28,10584],[30,13050],[32,15872],[36,22680],[40,31200],[48,54144]]
The theorem, not the finite BFS, supplies every modulus.

## Archive roots
- [Temporal tribonacci five-slot stencil](https://github.com/eliottcassidy2000/math/commit/417b972498cc30b232b8890642acf967382a8774): the same kind of named M clock must survive transport.
- [Six-site reversal path fixed-anchor CRT](https://github.com/eliottcassidy2000/math/commit/065d34a4422a550f2fd019615d7da4842cdd518c): actual common integer word across two charts instead of independent local answers.
- [Mixed CRT zero-gap order profiles](https://github.com/eliottcassidy2000/math/commit/9e879898fb7ab002b461fbc2054037918f20b43e): separate discrete activation from leading convexified arithmetic behavior.
This is a full finite modular theorem for a positive construction grammar, not a proof of exact integer Chan–Pak reachability. All congruence obstructions allowed by the chart equations are exhausted, making global magnitude constraints unavoidable.