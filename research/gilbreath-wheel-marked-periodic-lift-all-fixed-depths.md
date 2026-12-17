# Every four-site wheel tape lifts without zeros through any fixed depth

The [full four-site return language](https://github.com/eliottcassidy2000/math/blob/c1e90dbadd35d93a768c875db17ceaa3f130728f/research/gilbreath-four-site-wheel-exact-return-language.md) gives 2^(m−1) tapes at length 4m and a lift through any finite odd wheel with positive constant row at depth three. A constant row then collapses. The following marked lift removes zeros through **any prescribed finite depth**, with bounded gaps independently of tape length. It retains the wheel residues and the physical signed second-difference tape; their count does not shrink at any fixed tested depth.

## Periodic lift theorem

Let P be any strictly increasing finite integral tape of odd values, with gaps bounded by G. Let Q be a positive odd modulus and R≥2. Set B=2^R+2, L=R+1 and choose an odd K≡1 mod Q with K>2Q·2^R·B^R. Replace each entry by
```
P'_i = K P_i + 2Q B^(i mod L).
```
Every original residue modulo Q, and parity, is unchanged. Gaps remain strictly positive and are bounded by K G+2Q B^R. All nonzero signed raw second differences of P retain their signs. Moreover *no cell in rows 1 through R of the iterated absolute-difference triangle of P' is zero*. There is a uniform lower bound of one for the resulting integer cells (and two above the odd tape).

To prove the last assertion, fix any cell of order r≤R and freeze the actual signs of all subtractions in its dependency triangle; if any choice is tied, pick either sign. The cell is then a linear form in r+1 consecutive inputs. Each outermost coefficient is ±1, because at a boundary a single path reaches the selected cell. Each other coefficient is at most a binomial coefficient in absolute value, and the sum of absolute values is at most 2^r. On a window of at most L columns the exponents i mod L are all distinct. Consequently the same linear form on the periodic correction is nonzero: in a polynomial with coefficients bounded by 2^R the highest nonzero term dominates the sum of every lower term at B. Its absolute value is at most 2Q·2^R·B^R<K, so it cannot cancel a nonzero integer multiple of K, and when the base linear form is zero it still survives. This proves the simultaneous claim without fixing signs at any layer in advance.

## Consequence for prime-side obstructions

For each Q, the wheel tape with half-gaps in [Q−2,3Q+2] supplies the initial P. For all m and any fixed R the 2^(m−1) distinct complete return signatures survive at their specified lengths with physical gaps at most K(6Q+4)+2Q B^R. They keep the same residue wheel, not merely the same number of residue classes. For an individual tape, incorporating the odd primes up to the number of entries into Q guarantees admissibility; larger primes cannot be covered by fewer than p entries. The linked finite hole-blocking argument and Dickson's conjecture then realize each particular tape as a translated run of consecutive primes. Neither the bounded-gap assertion for a fixed wheel nor this conditional transfer places such a run at the leading prime 2.

The key separation is between visible raw signs and hidden cancellation at deeper cells. A finite periodic address is enough to mark a unique endpoint in each local dependency triangle, so the finite wheel and a fixed number of nonzero absolute rows can be met simultaneously. This does not construct one bounded-gap tape nonvanishing at every depth, and gives no counterexample to Gilbreath's conjecture.
