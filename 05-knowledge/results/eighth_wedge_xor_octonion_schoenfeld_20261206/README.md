# The one-eighth wedge: binary masks, octonion signs, and the prime-error constant

## 1. A square has eight sectors, but its cells on the walls must be counted

On an 8×8 square use binary addresses r,c in 0,…,7 and midpoint coordinates r−3.5,c−3.5. The eight D4 sectors have equal continuous area. For a discrete sector count interior cells with weight 1 and diagonal-wall cells with weight 1/2. (There are no cells on the central horizontal and vertical axes.) A sector then contains six interior cells and four half-weight cells, making exactly eight, not a collection of eight interchangeable interior sites. The full grid has six interior orbits of size eight and four wall orbits of size four.

There is an exact bridge to the binary matrix. Color (r,c) by r XOR c. Each of the eight colors is a perfect matching between row and column addresses. Swapping axes preserves the color; reflecting one axis takes color a to a XOR 7, since 7−r=r XOR 7. Hence the four paired colors {a,a XOR 7} are invariant under D4, six crossing and four half cells arranged so that every wedge contains precisely **two units of each paired color**: each pair has 16 cells globally and the weighted sector split is eightfold and equivariant. The wedge r≥4,c≥r sees only XOR colors 0,1,2,3 individually, not all eight. Thus an equal partition survives only after pairing the channels. This is distinct from the [earlier 39-entry binary-grid identity](../binary_39_alternating_63_golden_triples_20261206/README.md).

## 2. Odd multiplication tables: the wedge sees square roots on its wall

For odd m use centered representatives of Z/m. D4 acts by changing signs and interchanging the factors of rc, so the multiplication table is equivariant if products are read as signed pairs {t,−t}. At the four central entries in the usual 0,…,m−1 chart, the addresses (m±1)/2 are negatives of each other, and their four products are two copies each of +4^(-1) and −4^(-1). This is the same local sign pairing in the prior odd-table discussion, not a claim that every odd modulus has a field multiplication table.

Here is an exact signed-fiber formula for t nonzero. Let
    F_m(t)=# {(r,c):rc=t mod m},
    R_m(t)=# {r:r²=t mod m}.
Then the number of D4-orbits of cells with product in {t,−t} is
    (F_m(t)+R_m(t)+R_m(−t))/4,
where
    F_m(t)=sum_(d|gcd(t,m)) d phi(m/d).
For the product formula group r by d=gcd(r,m): there are phi(m/d) such r, each with d solutions exactly when d|t. The signed fiber has 2F_m(t) cells, no axes, and precisely 2(R_m(t)+R_m(−t)) wall cells on the diagonals. Interior orbits have size eight and diagonal orbits size four. This proves the formula and locates the square-root correction on the wall. A sector with fractional boundary weights instead has total weight F_m(t)/4, by equivariance.

For an odd prime p, F_p(t)=p−1 off zero. If p≡3 mod 4, exactly one of ±t is a square, so every nonzero signed fiber has (p+1)/4 orbits. At p=7 that is two per signed class. If p≡1 mod 4, both or neither are squares, so the orbit total is (p−1)/4 plus one in the square classes. This is the quadratic-character distinction, and CRT can evaluate the roots for composite m. At m=9 the signed unit class ±1 has two orbits, whereas ±3 has three: already the multiplication incidence, not just the diagonal correction, has changed. The origin/zero-product fiber needs its own axis bookkeeping and is excluded from the displayed orbit formula.

## 3. The genuine binary–octonion–Bott bridge

Index the octonion units by the additive addresses of F8=F2[theta]/(theta³+theta+1); use e_0=1 for zero and e_(theta^j) for the seven imaginary units. The unsigned product address is a+b, i.e. XOR. The sign for two distinct imaginary inputs is positive exactly when the exponent difference j−i belongs to {1,2,4} mod 7, and e_a²=−1 for a≠0. Indeed 1+theta=theta³ supplies the oriented Fano triple (i,i+1,i+3), and its cyclic edges have differences 1,2,4. Its translates account for every pair. This is the cyclic octonion convention in [Baez, The Octonions](https://arxiv.org/abs/math/0105155); [Baez's cyclic chart](https://math.ucr.edu/home/baez/twf_html/week59.html) also explains doubling.

The supports of the eight left-multiplication matrices L_a are precisely the eight XOR masks above (a=0 is the identity). The seven L_a for imaginary axes are signed permutation matrices and satisfy
    L_a L_b + L_b L_a = −2 delta_(a,b) I.
For a single imaginary unit, alternativity gives L_a²=−I; polarizing L_u²=−||u||²I for imaginary u gives the relation. Dropping the signs leaves commuting XOR translations and loses the entire Clifford relation. This represents the seven-generator real Clifford algebra on eight dimensions; it does not identify that full algebra with its one matrix image. The [Atiyah–Bott–Shapiro stabilization](https://webhomes.maths.ed.ac.uk/~v1ranick/papers/abs.pdf) is Cl_(0,n+8)≅Cl_(0,n) tensor M16(R). The eight is a period of algebra type, with a factor 16 in module size, not eight identical cells or an arithmetic orbit period. See the [earlier marked-periodicity work](../collatz_bott_marked_periodicity_20261007d.md).

Field Frobenius permutes the imaginary exponents by j→2j, preserving the signs since 2{1,2,4}={1,2,4}. It fixes 0 and 1 as field addresses and rotates the two other triples. The Euclidean square's paired mask partition depends on the binary frame: its complement vector is whatever address the three ones encode. Choose a basis whose vector sum is field 1 (e.g. theta,theta²,1+theta+theta²). Then Frobenius preserves the paired colors on F8/F2 and acts as 1+3 on them. This is a literal four-channel quotient of the eight masks, analogous to the earlier four-point Frobenius clock, but the geometric wedges themselves need not be Frobenius invariant. Mod-seven doubling controls exponents; ordinary multiplication modulo eight is not this algebra.

The octonion signs on the seven imaginary axes give the Paley tournament at 7. The [phase-area tournament from the zeta note](../zeta_second_harmonic_tournament_moment_20261206/README.md) cannot reproduce it with all arc weights nonzero: each out-neighborhood of a rank-two angle board is linearly ordered inside a semicircle, but the Paley out-neighborhood {1,2,4} of 0 is cyclic. Thus a richer signed matrix really does carry relational data that a single planar phase Gram cannot.

## 4. Which eight occurs in the prime error?

The main term li(x) describes average prime density; RH concerns the power scale of the fluctuations around it, not the sign of li(x)−pi(x). Conditional on RH, [Schoenfeld's 1976 Corollary 1](https://electronicsandbooks.com/edt/manual/Magazine/Mathematics%20of%20Computation/1960-2002/pdf/1976_v030_n134/2005976.pdf) gives the explicit |pi(x)−li(x)|<sqrt(x) log(x)/(8π) for x≥2657. The repo already traced its coefficient in [the earlier Schoenfeld audit](../schoenfeld_level11_torsion_flags_20261129/README.md). A compressed version is:
    positive zero density ~ log(T)/(2π);
    conjugate pairs and integral of log(t)/t yield absolute reciprocal weight ~ (log T)²/(2π);
    smoothing sets T_1 on the sqrt(x)/log(x) scale, hence log T_1~(1/2)log x.
The squared half-log is the factor 1/4 turning 1/(2π) into 1/(8π). Partial summation from weighted primes to the prime count removes one log. This describes the leading term of the explicit *bound*, not the magnitude or a sharp coefficient of the error itself.

The previous PDF's phase has a different eight: in the [Stirling expansion of Riemann–Siegel theta](https://rke.abertay.ac.uk/files/32381475/Paris_RefinedAsymptoticsOfTheRiemann_Siegel_Published_2019.pdf), Im((s−1/2)log s) at s=1/4+it/2 contributes (−1/4)(π/2)=−π/8 to theta. Thus theta/π has a −1/8 shift and the phase exp(−2i theta) acquires a common factor exp(iπ/4), a literal octant rotation. That common factor cancels from every oriented area edge and from the modulus of every harmonic. It cannot be the source of the prime error coefficient. The second-harmonic paper's 8/9 is another separate mechanism, namely 1−(1/3)² from the accessible probe length, with conditional analytic inputs.

The useful principle is to specify what an eight is measuring before transporting it: a group-sector mass, a sign-sensitive support decomposition, a Clifford period, a common phase offset, or a squared scaling cutoff. The first three share explicit binary matrices; the last two arise from analytic estimates. No numerical coincidence makes one a proof of the other.

Replay: node replay.js checks the weighted binary wedge, the octonionic Frobenius and signed anticommutators, and the modular orbit formula for every nonzero signed product class of every odd modulus through 101.
