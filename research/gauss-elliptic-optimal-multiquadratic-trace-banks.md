# All optimal multiquadratic trace banks, and a density-zero universal bank

Use [the multiquadratic trace-bank criterion](https://github.com/eliottcassidy2000/math/blob/38b0e6fb901e812284cfa5e653cffbfa32451989/research/riemann-elliptic-multiquadratic-lanes-and-unique-mod24-triple.md) and [the marked two-shore tournament read](https://github.com/eliottcassidy2000/math/blob/e91f757e473ed02696e92c992e730c1c23f619c6/research/gauss-elliptic-two-octal-trace-lanes.md). All statements concern cofinite exact trace streams over Q, not finite rank computations.

**Every multiquadratic extension of rank r≥2 has an identifying bank of exactly r lanes.** If it contains m rational CM fields, the number of minimum unordered banks is exactly
[
  \frac{\prod_{i=m}^{r-1}(2^r-2^i)}{(r-m)!}.
]
Each of those lanes has relative prime density 2^(-r). In particular the nine CM fields together give a unique nine-lane bank of density **9/512**. Adding auxiliary independent quadratic fields makes the sharp density for that quotient as small as desired. A single universal bank of primes of relative density zero also exists.

## Counting minimum banks

[Daniels–Lozano-Robledo's rational CM table](https://alozano.clas.uconn.edu/wp-content/uploads/sites/490/2014/01/Daniels_and_Lozano-Robledo_2.pdf#page=2) lists discriminants −3, −4, −7, −8, −11, −19, −43, −67, −163. Their square classes are independent: seven use distinct odd primes, −8 supplies the prime 2, and −4 supplies the sign. Any subset in the character group of a multiquadratic extension is therefore independent too.

A minimum r-element bank must be a basis of the binary quotient, since it must distinguish non-CM quadratic twists. A CM hyperplane needs r−1 of those basis vectors to generate it, so the corresponding character is exactly one of the dual basis forms. Conversely if this holds for every CM character the criterion proves sufficiency: all the needed stabilizers are generated, and their observed sets are nonempty when r≥2. Therefore the unordered minimum banks correspond bijectively to unordered completions of the fixed list of m independent CM characters to a dual basis. There are 2^r−2^i ordered choices for the next vector after i choices. Divide by (r−m)! because only the extra characters were ordered. If all nine characters supply the whole extension, the minimum bank is the unique set of their nine dual vectors. For ranking beyond nine, choose distinct fresh positive prime square classes. This does not introduce a new rational CM character.

## A density-zero bank, using nested finite banks

Begin with all nine CM characters and append independent character coordinates indefinitely. At rank r take the cosets whose coordinate vector has Hamming weight at most one, so the ordinary basis bank is included along with the identity. These Chebotarev prime sets A_r are nested and have densities (r+1)/2^r. Each A_r alone identifies all Q-isogeny classes, so for any nonisogenous pair there are infinitely many good primes in A_r where the traces disagree.

Enumerate the countably many nonisogenous rational pairs. For each r choose a finite interval after the previous one containing a fresh disagreement prime in A_r for every one of the first r pairs; this is possible by the preceding infinitude. Retain the primes in A_r in that interval. Every pair has infinitely many disagreement primes in the resulting single bank, so deleting finitely many primes cannot spoil identification. For each fixed R all intervals from R onward lie in A_R. Its upper relative density is therefore at most (R+1)/2^R for every R, hence zero. This is an existence proof by nested banks, not an effective stopping rule for rank or an assertion about any fixed thinning of a Paley stream.
