# Cycle 105/223 — 000038: Gilbreath maximum cone and exact prime-wheel/Pascal cap

Pinned 000038 title inspires recovering a hidden state from a visible output. This is independent prime-gap and cellular-automaton mathematics. It gives a finite local theorem on the infinite prime-gap array, not a cryptographic analysis.

Write D x_i=|x_{i+1}−x_i|. A cell at depth t is determined by the t+1 consecutive initial entries in its cone.

## Exact maximum principle over every integer alphabet
If 0<=x_i<=M, M>0, then D^t x_i=M **iff** all t+1 original entries are in {0,M} and their endpoint bits have odd Pascal sum at depth t. Proof by induction. To attain M at a parent its two children must be 0 and M. By induction the child with value M has every entry in its base interval divisible by M. The zero child's base interval overlaps all but a single endpoint. If that last endpoint were nonzero modulo M, its nonzero residue (up to sign) would survive the unique boundary path through the absolute differences against entries divisible by M; the child could not be zero. Thus the entire cone is endpoint-only. For endpoint-only tapes absolute difference divided by M is XOR, yielding the Pascal parity condition. For M=1 this is precisely ordinary binary Pascal transport. No assumptions on the intervening signs are needed.

In particular any interior value anywhere in a cone destroys its exact maximum, irrespective of how many maximum entries it contains. The familiar ternary {0,1,2} binary-cleaning implication is an instance: any 1 in the input cone rules out output2.

## Apply to consecutive prime half-gaps
Let x_j=(p_(j+1)−p_j)/2 for consecutive odd primes in a block, and suppose all its half-gaps lie in [1,M], M>=3. At positive depth the ceiling is H=M−1. For D^t x_i to equal H with t>=1, apply the maximum principle to the first difference row: all its t cells must be 0 or H, with at least one H. Since adjacent original entries differ by either0 or M−1, all original half-gaps in that cone must lie in {1,M}. Then the output is exactly H times the depth-t Pascal XOR of their type bits.

Assume primes in the cone exceed3. Modulo3:
- M=1 mod3: both allowed gap increments congruent2, so no two such successive gaps are possible. The maximal value H never occurs at t>=1.
- M=2 mod3: the two increments are opposite nonzero residues; avoiding residue0 forces strict alternation. Every t>=2 difference vanishes on these endpoint-only cones.
- M=0 mod3: the large gap leaves residue unchanged, the small gap changes it. In a string avoiding residue0 there can be at most one small gap. A constant large-gap string has zero positive-order differences. Thus any maximal cell has exactly one small gap with L large gaps before it and R after; t=L+R. Its Pascal coefficient is binom(t,L) odd iff L&R=0 by binary binomial expansion.

## Exact next-prime wheel cap
In the last case let q be the smallest odd prime not dividing M, assume all primes in the cone exceed q, and put a=M^(-1) mod q, 1<=a<=q−1. Normalize residues by dividing by 2M modulo q. Large gap increments now +1, small +a. Let z∈{1,...,q−1} be the site immediately before the small gap, w=(z+a) mod q nonzero. Then
```
L<=z−1, R<=q−1−w, L&R=0.
```
The exact maximum depth allowed by this one-prime wheel and Pascal register is
```
T_q(a) = q−3                                     if a=1;
         min(2^ceil(log2(q−1))−1, 2q−2−a)       if a>=2.
```
Proof: no-wrap z+a<q gives L+R<=q−2−a, attainable with L=0; wrap z+a>q is possible iff a>=2. In that branch elimination of z gives exactly L,R<=q−2 and L+R<=2q−2−a (nonnegative integers). Since L&R=0, their sum fits at most the binary width of q−2. Conversely every integer t up to 2^ceil(log2(q−1))−1 admits a disjoint split L,R<=q−2: if t<=q−2 take t,0, otherwise split off its highest bit. This proves the sharp wheel-only bound. It does not assert the existence of primes for arbitrary admissible residues.

Example M=3 q5 a2 gives T=3, M6 q5 a1 gives T=2, M15 q7 a1 gives T=4, M30 q7 a4 gives T=7, M105 q11 a2 gives T=15. Beyond T the maximal H=M−1 cannot occur, so the entire cell is bounded by M−2 on any such actual prime cone. This is sharper than just pricing the lengths of the two constant-gap runs, which misses the Pascal condition.

## Prime gaps at most 8: exact binary wall at depth 4
For M=3, H=2 is excluded for all t>=4 by q5,a2. For M=4 the first-row ceiling3 cannot occur because M=1 mod3, so first-row values are in {0,1,2}. Attaining2 at depth t>=2 therefore requires all first-row inputs in its cone to be 0 or2. The original half-gaps have a common parity: either {1,3} or {2,4}. The former is the M3 theorem, ruling out t>=4; the latter has gap increments 4 or8 modulo3, which must alternate, yielding zero after two differences. Thus for any consecutive-prime block above5 with every gap<=8, every cone of depth>=4 entirely contained in that block is binary in the half-gap normalization. This excludes all orange >=4 cells in that local region of the unscaled difference array. It does NOT bound unbounded prime gaps or prove the infinite leading-one assertion.

Depth4 is sharp for both caps6 and8: primes 47,53,59,61,67 give half-gaps [3,3,1,3], whose third difference is 2. A sieve through2,000,000 checks actual prime windows above5: cap6 at depths2,3,4 respectively 5919,1691,520 windows with 541,234,0 high cells; cap8 10410,4054,1584 with 541,234,0. All counts use true consecutive primes. For every deeper contained cone, apply depth4 at each position and propagate the binary row.

## Three historical roots
- [Pascal transport for positive cones](https://github.com/eliottcassidy2000/math/commit/d67036ef692c8851deb24e939e56173638801110): exact boundary path plus digit parity, now with a maximum-alphabet gate.
- [Session243 audited prime-gap bridges](https://github.com/eliottcassidy2000/math/commit/c6b359b9c0cae3e26101657f648e70b008e99c0c): real consecutive-prime blocks rather than a surrogate tape.
- [Session297 prime-wheel parity cutoff](https://github.com/eliottcassidy2000/math/commit/d0f4bda6c173eccbe2443778928417eb40d30b09): keep the actual signed wheel state and combine with L&R=0.
- Peer recent named Fourier and Moore finite support walls, especially Littlewood's characteristic-dependent margins: maximum output is decided by complete named cone rather than only its parity. This is a finite local mechanism toward the larger Gilbreath conjecture.
