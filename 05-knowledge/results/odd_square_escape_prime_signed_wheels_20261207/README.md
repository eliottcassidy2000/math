# The prime bracket, its three escaping primes, and the signed norm wheel

The [September 23 bracket census](../procgen_numerology_20260923_odd_square_brackets.md) and the [September 24 escape ladders](../procgen_brackets_20260924_pairings_transitions.md) already recovered the bracket and the proof that only 2,3,11 can reach a multiple in their own row. Here we separate the two lists, decode the proposed extra slots, and identify an exact relation between the left and right endpoints and the 7→21→63 chain.

## Bracket convention and the hidden tripling row

Let B₀={1} and Bₙ=((2n−1)²,(2n+1)²] for n≥1. The full prime row is its primes followed by its right-end square as a sentinel, not a prime. The strict row sets aside 2,3,11. These are exactly the primes p for which 2p lies in the same bracket; if 2p is already too large, all other multiples are larger. For n≥3 the ratio of the right and left endpoints is at most 49/25<2, so only the first two rows can contain an escape. They give 2→4, 3→6, 11→22.

The literal prime lists have no a–e entries. But there is an exact, ordered interpretation of all five blanks suggested by the prior row: triple the whole strict row (13,17,19,23,25). This gives
    (a,b,c,d,e)=(39,51,57,69,75).
The first lands in B₃ and the other four in B₄, exactly in the indicated positions. These are tagged descendants, not primes, and must not be counted in prime-row lengths. In particular e descends from the square sentinel, not from a prime. Positions alone do not logically fix c and e if one does not impose a tripling rule. This is an explicit use of the tripling edges, not a statement about Collatz orbits.

Including the sentinel, strict lengths starting from B₀ are
    1,3,5,7,8,9,10,10,14,12,14,15,16,16,18,17,20,20,20,22,24,21,24,24.
Full lengths starting from B₁ are
    5,6,7,8,9,10,10,14,12,14,15,16,16,18,17,20,20,20,22,24,21,24,24.
The repeats occur at B₆,B₇ and B₁₆,B₁₇,B₁₈. If Uₙ=(2n+1)², a full length of 10 means Δπ(Uₙ)=9, and a length of 20 means Δπ(Uₙ)=19, where Δ subtracts the previous endpoint. Repetition means the sampled π-values happen to be evenly spaced over those steps, even though the widths are 8n. The exact fixed-prime wheel below does not force these two repetitions.

For B₁ onward the **full** left gaps begin 1,2,4,4,2,6,4,2, while the strict left gaps begin 4,4,4,4,2,6,4,2. The full second gap is 11−9=2, not 4. The right gaps begin 2,2,2,2,8,2,2,6 and are unchanged because none of the removed primes was a row maximum.

## 3 and 11 are the first two left +2 candidates, and the only escaping primes on that rail

For odd m, m²+2≡3 mod 8 and m²−2≡7 mod 8. At m=1 and m=3 the left candidates m²+2 are precisely 3 and 11. Among the 3 mod 8 primes, these and only these escape their own bracket: the full escape set is {2,3,11}. Moreover for odd m>1 a prime m²+2 requires 3|m, since otherwise m²+2 is a larger multiple of 3. So all later prime left +2 contacts are on the narrower 11 mod 24 rail. Removing 3 and 11 leaves m=9, p=83 as the first left gap 2, after four successive 4s. Conversely 3 never divides m²−2. Neither ±2 candidate is eliminated by 5, since 2 and −2 are nonsquares modulo 5. At 7 the +2 candidate is never killed, while the −2 candidate is killed at m≡±3 mod 7 (unless the candidate is 7 itself). These are exact local filters, not sufficient primality tests.

## What really repeats every five

As m=2n−1 varies, its square mod 5 repeats as 1,4,0,4,1. Among the first four candidate offsets +2,+4,+6,+8, the residue 0 loses none to 5; residue 1 loses +4; residue 4 loses +6. This is a genuine periodic advantage for *eligibility* in every fifth row n≡3. It is not a periodic prime occurrence. Even the earliest eligible location also depends on other primes. For example, screening only by 3 and 5 and averaging the distance from an odd square to its first eligible even offset over each of the three mod-5 groups gives, exactly:
    m² mod 5          0    1    4
    upwards         10/3 14/3 10/3
    downwards         2    2    2
For the first row: at m≡0 mod3 the first candidate is +2; otherwise +2 fails and the next allowed offset is +4 or +6 depending on the mod-5 class. All downward first candidates −2 survive this two-prime screen. This is a clean distinction between the exact wheel and the [archived mean prime gaps](../procgen_numerology_20260923_odd_square_brackets.md), whose additional variation is not explained by a two-prime test alone. A Bateman–Horn prediction for polynomial primes is heuristic, and not a uniform short-interval result or a proof that every bracket contains a prime.

There is an exact all-scale affine law for any fixed odd wheel modulus M. Let W_M(n) count the odd integers in Bₙ coprime to M, including the endpoint if it qualifies. These candidates are L+2j, 1≤j≤4n, with L=(2n−1)². Shifting n by M gives the same L modulo M and appends 4M slots. The step 2 is invertible modulo M, so
    W_M(n+M)=W_M(n)+4φ(M).
Thus a periodic, exactly repeating arithmetic correction does lie behind the prime brackets, but only for the finite-wheel census; it does not force the full prime-count plateaus.

## The two square channels give a literal 7→21→63 norm test

One can retain the +/- reading as two quadratic norms:
    m²+2 = Norm(m+√−2),    m²−2 = Norm(m+√2).
Thus 3=1²+2 and 11=3²+2 are the first two contacts on the imaginary side. On the real side, 7=3²−2. At 21 both readings fail: 3 dividing a²−2b² forces 3|a,b, and 7 dividing a²+2b² forces 7|a,b, because the respective nonsquare residue tests have no nonzero root. Both prime factors occur only to the first power in 21. The same even-valuation condition holds for rational coordinates by clearing denominators. At 63 the real norm returns by scaling both coordinates: 63=9²−2·3². So the real norm channel reads YES, NO, YES on 7,21,63, while the tournament Hamiltonian spectrum reads NO, NO, YES. This is a shared return at 63 with an explicit mismatch at 7, not an identification of the obstruction. The imaginary norm channel rejects all three because their 7-adic exponent is odd. Multiplication and the sign-changing square readouts have a literal relation here, without using the names as a proof of a tournament theorem.

## Replay

~~~python
from math import isqrt
def prime(n):
    return n >= 2 and all(n % d for d in range(2,1+isqrt(n)))
for n in range(1, 25):
    l,u=(2*n-1)**2,(2*n+1)**2
    p=[x for x in range(l+1,u) if prime(x)]
    q=[x for x in p if x not in (2,3,11)]
    print(n, len(p)+1, len(q)+1, p[0]-l, q[0]-l, u-p[-1])
~~~
