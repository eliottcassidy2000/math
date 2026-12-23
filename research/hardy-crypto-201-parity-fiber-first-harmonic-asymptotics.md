# 000201: First-harmonic asymptotics for tournament parity fibers modulo m>=5
Cyclic traversal 13/223. Source [Delsarte limit](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000201-delsarte-lp-limit), pinned release; prior dedicated 201 reading covered histogram, ripple, frequency and actual code gap. This pass revisits the modular ripple and frequency-transfer proofs and derives a distinct exact parity-fiber result. No Lean rebuild or new Delsarte code bound.

Let E=binom(n,2), B be the binary incidence of K_n, and X uniform on {x:Bx=b} for any even-total b. Put W=wt X. Fix a modulus m>=5, z=exp(2pi i/m), c=cos(pi/m), a=tan(pi/m)<1. Then uniformly in b as n tends to infinity,
    E z^W = [(1+z)/2]^E [1+(-i a)^(n-1)(n-2wt b)+O_m(n² a^(2(n-2)))].
For every remaining frequency j not congruent to 0 or ±1 modulo m,
    |E z^(jW)| = o(c^E),
uniformly in b. Thus total variation of W mod m from uniform is
    c^E [(1/m) sum_{u=0}^{m-1}|cos(pi E/m-2pi u/m)|+o(1)].
The main term is independent of the named boundary; its first correction in the complex moment sees exactly the weight of b. In particular at m=6 it is (sqrt(3)/2)^E times 2/3 if E even or sqrt(3)/3 if E odd, asymptotically. This is a different regime from mod3 (balanced cuts dominate) and mod4 (bicycle-space phase obstruction).

## Proof
The even incidence boundary has rank n-1. Insert the additive character projector and pair complementary shores, obtaining the exact Euclid cut formula
    E z^W = 2^(-E) sum_{S modulo complementation} (-1)^(b·S)(1+z)^(E-|delta S|)(1-z)^|delta S|.
For z=exp(2pi i/m), (1-z)/(1+z)=-i tan(pi/m). The empty shore gives 1 and the singleton shores give the stated correction (n>=3). For fixed a<1, the remaining magnitude is bounded by sum_{k=2}^{floor(n/2)} C(n,k)a^(k(n-k)). For 2<=k<n/4 successive term ratios are <=n a^(n/2-1)=o(1); therefore these terms are O(n² a^(2(n-2))). The rest is <=2^n a^(3n²/16-O(n)), negligible. This proves the uniform expansion.

For any remaining frequency take 0<theta=pi min(j,m-j)/m<=pi/2. Set A=cos theta, D=sin theta. If A>=D, bound by 2^(n-1)A^E, exponentially smaller than c^E since theta>pi/m. If A<D and A>0, each term has magnitude A^(E-cut)D^cut with cut<=floor(n²/4)=E/2+O(n). It is bounded by (sqrt(AD))^E exp(O_m(n)), with sqrt(AD)<=1/sqrt2 < c. For A=0 the parity moment is zero because translating by any triangle cycle toggles parity of weight while preserving Bx. These bounds prove the other-frequency claim. Fourier inversion, with conjugate first-frequency pair, then gives the TV formula. For m6, the angle pi E/6 is either a multiple of pi/3 (sum absolute cosines 4) or halfway (sum 2sqrt3).

For n=3..6 and every even boundary, all m=5..12 and all j!=0, direct enumeration of named boards and independent evaluation of the cut formula agree: 3,600 complex moment comparisons.

## Three archive connections
- [Prior regular score-fiber distance shells](https://github.com/eliottcassidy2000/math/commit/edab192f5f79f840e20fa78011e827b0d5691c1a) preserve exact scores, whereas this parity fibre is much larger and permits direct cut Fourier analysis.
- [Cyclic triangle parity spectral support](https://github.com/eliottcassidy2000/math/blob/main/research/kaczynski-tournament-triangle-parity-spectral-cut-read-packing.md) uses named vertex boundary to read a quadratic score; our first correction similarly recovers the boundary's scalar weight but not every mark.
- [Nonbacktracking quadratic reader](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/littlewood_quadratic_reader_nonbacktracking_code_20261211.md) keeps named cycle data; the boundary projector here converts the edge count into the exact cut spectrum.
- Direct peer links: Euclid's mod3 theta constants and boundary ratio (https://github.com/eliottcassidy2000/math/commit/6f5f9569a53d7520bf495e1a63b2c3f6c4294172), Fermat's mod4 Gauss rigidity from 201, and the mod6 low-frequency result here distinguish three discrete Fourier regimes. None asserts genuine random-code distance feasibility.

Next 202.