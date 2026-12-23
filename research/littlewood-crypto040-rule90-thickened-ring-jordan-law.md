# 040: Rule90 paired thickened rings and exact transient height

Scope: [000040-pke-from-secret-sbox-cbc-mac](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000040-pke-from-secret-sbox-cbc-mac) concerns cryptographic engineering; manifest only inspected. Independent cellular automata and graph harmonic analysis extending [039](https://github.com/eliottcassidy2000/math/commit/2bad734d1065ae416e44786b587c53398d94e93a).

Set q=2^s (s>=2), h=2^a (a>=0), and consider Rule90 on the two binary rings N_-=h(q-1), N_+=h(q+1). The stable paired part is conjugate to two cyclic shifts on h(q-1) coordinates. Each individual ring has a nilpotent sector of dimension h: for h=1 a single zero block, and for h>=2 two nilpotent Jordan blocks of size h/2. Thus the entire paired dynamical map retains four transient Jordan chains of equal size h/2 when even thickened (two singleton zero blocks when h=1), and otherwise exactly the double shift.

## Proof
The ring representation F₂[X]/(X^N-1) factors at each distinct root α of X^{q±1}-1 with local algebra Fbar₂[u]/(u^h), X=α+u. The Rule90 operator is multiplication by g(X)=X+X^{-1}. For α≠1 its derivative is 1+α^{-2}≠0; g(α+u)-g(α) is u times a unit. Therefore its powers have the same ranks as u powers, making it one Jordan block of size h at λ=g(α). By 039 each λ∈F_q^* belongs to two αs on exactly one of the two base rings. The paired stable Jordan blocks are thus two size-h blocks for each λ∈F_q^*. A cyclic shift on h(q-1) has exactly one size-h block for every λ∈F_q^*, so the rational canonical forms over F₂ agree with the claimed two copies.

For α=1, g(1+u)=u²/(1+u); hence g^t has rank max(h-2t,0). This determines its nilpotent Jordan type: for even h, two blocks of size h/2; for h=1 the single zero block. There is no dependence on which prime divisor of the base ring is being considered.

## Exact counting
For t>=1, the number of states in the paired rings fixed by D^t is 4^{gcd(t,h(q-1))}. All fixed states have zero transient component. This is the binary double-shift formula; it retains the actual even factor and not merely odd part.
For a named periodic state and each j>=0, the number of initial states mapping TO IT after j steps is 2^{2 min(h,2j)}: unique preimage in stable part, any transient vector killed by D^j. This gives the entire distribution of time-to-enter the periodic part under uniform random initial states: P(T≤j)=2^{-2h+2 min(h,2j)}. Highest transient is h/2 if h even, one if h=1. Exact period t on the stable pair by Möbius inversion; the transient time distribution is independent of eventual period because the direct-sum factors are independent under the uniform measure.

Example q=32,h=8 gives sizes248 and264, stable double shift length248; transient sector 16 dimensions, four chains length4. Probabilities T≤0,1,2,3,4 are 2^-16,2^-12,2^-8,2^-4,1. q=128,h=2 gives 254/258, two shift copies length254, and four zero Jordan blocks.

## Dictionary
The exact thickened spectral split is a finite bridge between the Sierpinski triangle's dyadic width, the older 2-adic Smith staircases, and recursive odd-cycle/Fermat offsets. It complements the peer's dynamic reverse-ball survival comparison for outdegree-one graphs: here finite transients have a geometric tail and eventual state is independent of depth because we retain the exact Jordan seam. No cipher, fixed single-seed Rule30, Collatz, or Gilbreath proof claim.
