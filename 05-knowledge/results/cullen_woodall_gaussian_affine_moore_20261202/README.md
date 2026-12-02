# Cullen–Woodall Gaussian certificates and affine Moore address tests

The [signed Cullen–Woodall clock](../cullen_woodall_signed_collatz_clocks_20261127/README.md) keeps a common center while exchanging the signs. The [fixed quadratic torus](../cullen_woodall_pollock_orbit_exact_20261129/README.md) previously did this with discriminant class \(-3\) in the paired-prime phase \(3\mid n\). The [Moore Fourier leakage test](../moore57_address_fourier_leakage_20261202/README.md) likewise keeps an address character while translations change its phase. Here we ask which part of each test actually survives a reversal.

## 1. The same Gaussian seed tests either sign

Write \(X=n2^n=k2^e\), with \(e=n+\nu_2(n)\), \(k\) odd, \(n\ge2\). For either candidate \(N=X\pm1\), take \(t\bmod N\) with \(\gcd(1+t^2,N)=1\), and set
\[
 z(t)=\frac{1+it}{1-it}
     =\frac{1-t^2+2it}{1+t^2}\quad\text{in }(\mathbb Z/N)[i], \qquad i^2=-1 .
\]
Then \(N\) is prime iff at least one seed satisfies \(z(t)^{X/2}=-1\); for a prime \(N\), exactly \(X/2\) residue seeds do. For the pair, the same formula modulo \(X^2-1\) certifies **both** iff the pair is prime, and then the CRT gives \(X^2/4\) successful seeds. This is a fixed-field formulation of a Lucas–Proth style test, not a claim of priority or an infinitude result; compare the [Woodall-specific Lucas tests](https://www.jstage.jst.go.jp/article/jsiaml/6/0/6_1/_pdf#page=1) and the repo's [one-seed machine](../cullen_woodall_prime_certificate_and_sieve_barrier_20261127/README.md).

**Soundness.** For any prime divisor \(q\) of \(N\), the reduced element has norm one. Its order divides either \(q-1\) or \(q+1\), in the split or field case respectively. The half-power equality gives exact \(2\)-part \(2^e\) in its order, hence \(q\ge2^e-1>\sqrt{X+1}\); the strict inequality uses \(k<2^e-2\). Thus \(N\) has no small divisor.

**Completeness and the character readout.** At prime \(p=N\) one has \(p\equiv1\bmod4\) for Cullen and \(3\bmod4\) for Woodall, so the two norm-one groups have the same order \(X\). The Cayley parameter gives every norm-one element other than \(-1\), with inverse \(t=y/(1+x)\) for \(x+iy\ne-1\). Exactly half the cyclic group has half-power \(-1\); the excluded point is not one of them. More explicitly, in either case
\[
 z(t)^{X/2}=\left(\frac{1+t^2}{p}\right).
\]
Use \(z(t)=(1+it)^2/(1+t^2)\). In the split algebra the numerator at exponent \(p-1\) is one; in the field its \((p+1)\)-st power is \(1+t^2\). Both reduce to the same quadratic character. Thus the ordinary real norm of one Gaussian seed supplies the **same kind of bit** on either side, even though the p-power map fixes each split coordinate and acts as conjugation in the field. The equality to a Legendre symbol assumes primality; a matching Jacobi symbol at a composite is not a certificate.

### The first constant seed that passes both local signs

For \(n\ge2\), both numbers have \((2/N)=+1\) as Jacobi symbols. The nonnegative seeds 0 and 1 cannot give two negative symbols, while seeds 2 and 3 both reduce to the character of 5. Among \(X\bmod5\) no pair \(X+1,X-1\) is simultaneously a nonsquare unit. Seed **4**, of norm **17**, has both symbols negative exactly when
\[
                X\equiv4,6,11,13\pmod{17}.
\]
Here the character of a positive odd candidate is tested by quadratic reciprocity with prime 17. These four phases follow by enumerating squares modulo 17. Moreover no arbitrary fixed list of trial primes can eliminate these phases: for a given finite list take \(n\equiv0\bmod24\) and \(n\equiv0\bmod q\) for all listed odd primes \(q\ne17\), and choose \(n\equiv4,6,11,13\bmod17\). CRT leaves infinite progressions; \(2^n=1\bmod17\) because 2 has order 8 there, and for every other listed prime \(X\equiv0\bmod q\). Thus the first common local seed can survive every finite list, without producing a prime pair or a successful half-power at an unverified candidate.

## 2. Permit the two affine signs on the seven-address Moore model

The cyclic address 7 is the Woodall number at index two. The useful property is not its name but its Fourier action: doubling permutes the two triples of nonzero frequencies as \(\{1,2,4\}\) and \(\{3,5,6\}\); negation swaps those triples and keeps each conjugate pair together. This is the same arithmetic distinction between doubling and reversal foregrounded in the [mod-eight synthesis](../chanpak_mod8_synthesis_span3_20261115/README.md).

Consider an exact degree-57 rooted Moore chart. Independently in each branch, mark seven addresses of eight sites each. For each strip propose an affine address map \(a\mapsto ma+u\) over \(\mathbb F_7\), with its inverse on the opposite strip. The actual strips can be any physical bijections. If the allowed multipliers form a subgroup \(L\le\mathbb F_7^\times\), test one sector for each orbit of \(L\) on the six nonzero frequencies. An orbit of size \(r\) yields \(57r\) orthonormal columns, is centered within branches, and contains the proposed maps' action at every strip. The exact compression \(Y\) of the leaf adjacency has zero trace and \(56I-Y-Y^2\succeq0\), as in the address Gram proof. Thus this sector costs at least \(s(15-s)\) in leakage trace where \(s=8\cdot57r\bmod15\).

For a strip let \(n_d\) count contacts with discrepancy \(d=b-ma-u\), and \(h=56-n_0\). In the Fourier block of each sector retain just the coefficient from target frequency \(c\) to source frequency \(mc\). Its absolute value is \(\left|\sum_d n_d e^{2\pi icd/7}\right|/56\). The other coefficients within the sector only increase the squared norm of the compressed strip, so dropping them gives an upper bound on leakage. Summing over sectors and over the two strip directions, Parseval gives the upper bound \(14(1-\sum_d n_d^2/56^2)\). As in the translation calculation, a positive \(h\ge2\) by balance, and this expression is at most \(14\cdot109h/56^2\). The result is a forcing ladder:
 
| Proposed multipliers | Sector sizes | Total minimum trace | Wrong contacts forced |
|---|---|---:|---:|
| \(1\) | \(1+1+1+1+1+1\) | 324 | 666 |
| \(+1,-1\), independently per strip | \(2+2+2\) | 108 | **222** |
| \(1,2,4\), the doubling subgroup | \(3+3\) | 72 | **148** |
| All nonzero multipliers | \(6\) | 54 | 111 by this test; **124** by the sharper [general permutation bound](../moore57_moving_address_gram_20261202/README.md) |

The sign and doubling together generate the full multiplier group, so their individual floors cannot just be combined in the mixed chart. This is a precise cost of giving the addresses additional freedom. The result does not force any actual Moore graph to have an affine address system or eliminate the graph. The replay checks the modular phases, all Gaussian parameter seeds at indices 2 through 9, and the affine-sector arithmetic.
