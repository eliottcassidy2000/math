# Local loss of the amplitude sign has an exact global height threshold

**Proved for the four-phase wheel reader.** The [partial-window inverse](https://github.com/eliottcassidy2000/abstract-structures/commit/0a96328189c7dd81c9bd783efa85bc7febcbbfa6) determines at each informative odd prime p either the amplitude d mod p or the sign pair {d,−d}; at primes with no informative nonzero gap, no such information is assumed here. Require d to be a unit at all informative primes, so the two signs differ. Let R be the product of primes supplying a signed read and Q the product of primes supplying a sign-pair read. These products are coprime and squarefree.

## Pure sign erasure: the first collision is a balanced factor split

If R=1 and Q>1, the map from positive unit amplitudes d≤H to their full wheel reports is injective exactly when

    H < (1/2) min_(AB=Q) (A+B).

Indeed a collision x<y means Q|(y−x)(y+x), and no odd prime dividing Q divides both factors, because x and y are units. Write y−x=Ar, y+x=Bs with AB=Q, r,s positive. Then y≥(A+B)/2. Conversely for a split with A<B the pair x=(B−A)/2, y=(A+B)/2 attains the bound and both are units. Every split can be ordered this way since odd squarefree Q>1 is not a square. The familiar bound H<√Q is sufficient but can miss the first ambiguity by a large factor. With just p=11, it first occurs at 5 and 6. This is the global version of the lost sign in the 26-vertex read, not a change in the local number of gap phases.

## Mixed signed and sign-pair primes: exact computation with at most two trials per split

A genuine collision assigns every signed prime to y−x. Thus pick B|Q and put A=RQ/B. The permitted positive r,s require r≡s mod 2, Bs>Ar, gcd(r,B)=gcd(s,A)=1. Conversely these conditions construct two positive unit amplitudes with all the requested equal reports. For a fixed split and parity, choose r=1 if odd or r=2 if even. This minimizes y: replacing any larger r of the same parity by 1 or 2 preserves gcd with the odd B and can only ease the inequality. Then choose the smallest s of that parity exceeding Ar/B and coprime to A. The smaller resulting y, minimized across splits, is the exact first ambiguity. If Q=1, this specializes to the ordinary wraparound of a signed CRT residue; no sign erasure is needed for ambiguity once amplitudes exceed the modulus.

One may also enforce coprimality to 15 for the actual four-phase component (when the observed primes are all ≥7). Replace the two choices of parity by residue classes of r and s modulo 30. Keep the pairs of classes satisfying r≡s mod 2 and Ar≠±Bs modulo 3 and 5. For each such pair take the **least** positive r in its class coprime to B, then the least s in its class coprime to A with Bs>Ar. Reducing r within the designated class preserves all constraints and improves the objective. The global height is the minimum of the resulting (Ar+Bs)/2. This shows why a locally legal first collision need not survive smaller wheel primes.

## A direction-sensitive example at 11 and 13

At length 26 both local reads lose the sign; at 25 only prime 11 gives the signed read; at 27 only prime 13 does; at 28 both do. All four claims have nonempty nonsingular support, so the local inverses apply. Requiring positive amplitudes coprime to 3,5,11,13, the first ambiguous pairs are

| Vertices | Signed primes | First pair |
|---:|---|---|
| 25 | 11 | (16,49) |
| 26 | none | (8,47) |
| 27 | 13 | (8,47) |

The 26-vertex pair remains indistinguishable after appending one vertex: 47−8=39 is divisible by 13, the newly signed prime, and 47+8=55 is divisible by 11, whose sign is still erased. In contrast, removing one vertex makes the 11 read signed and separates them. The small table can be replayed by enumerating positive units up to 49 and keying by d modulo each signed prime and d² modulo each sign-erased prime. At 28 no collision is possible below 143 by the signed CRT, independently of the extra filter at 3 and 5.

These are exact height guarantees for what is known from named modular observations. They do not recover actual prime starts or imply Gilbreath. Compare the [four-phase center-height result](https://github.com/eliottcassidy2000/math/commit/914f2b424cae6fa24c772771824828618a679322): bounding the positive integer amplitude is what can turn many local ambiguous descriptions into a unique global value.
