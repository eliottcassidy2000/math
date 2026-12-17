# Positive four-site return tapes occur on actual prime subsequences

Every word in the [four-site return language](https://github.com/eliottcassidy2000/math/blob/c1e90dbadd35d93a768c875db17ceaa3f130728f/research/gilbreath-four-site-wheel-exact-return-language.md) has infinitely many **unconditional prime realizations when the baseline is allowed to vary and the marked primes need not be consecutive**. The realizations can also make every unmarked position within any prescribed fixed distance B of a marked prime composite. This is a transfer from local admissibility to actual primes, not a proof of consecutive-prime occurrence or of Gilbreath's leading column.

## Keep the alternating positive lift

Write σ_i for the signs of a fixed return word of length L. Set Y_i=Σ_(j<i)σ_j and Z_i=Σ_(j<i, j odd)σ_j. In the source's positive lift the half-gaps are
```
G_i(Q)=(2+Z_i)Q+Y_i,  0≤i≤L.
```
Here |Y_i|≤2 and |Z_i|≤1, so these gaps are positive for Q≥3 and every coefficient of Q in a gap is positive. Start at a variable t and mark n=L+2 forms
```
P_i(t,Q)=t+2 Σ_(j<i) G_j(Q),  0≤i≤L+1.
```
Their coefficient pairs are (1,c_i), where c_i increases strictly with i. No two linear parts are proportional. On these marked primes the first absolute difference row of the normalized half-gaps alternates 1,1+Q; its next row is a positive constant Q.

Now impose Q odd and divisible by each odd prime ≤n. For such a prime ℓ, choosing t≡−4 mod ℓ gives P_i≡2x_i, where x_i remains in the source corridor {−2,−1,1,2}; the unused terminal sign is not needed and x_(L+1)=x_L because Y_L=0. None of these residues vanish. Take t odd at 2. At every other prime ℓ>n, regardless of the Q residue, at most n starting residues t are excluded, so there is always an allowed start.

## Fixed composite buffers without parallel prime forms

First fix a baseline Q_0 with the preceding restrictions and so large that its marked sites are separated by more than 2B. For each marked index i and nonzero integer h with |h|≤B, pick a different guard prime q_(i,h) larger than the entire span at Q_0 plus 2B and larger than n. Add the congruences
```
Q≡Q_0 (mod q_(i,h)),   t≡−(P_i(0,Q_0)+h) (mod q_(i,h)).
```
They leave all marked forms nonzero mod their guard primes: each marked difference from a buffered hole at Q_0 is nonzero and has magnitude less than the guard prime. CRT fixes two arithmetic progressions for t,Q. At every prime dividing their common step, all marked values are nonzero; at any other prime the t-variable still excludes at most n residues, and that prime exceeds n. Therefore the restrictions preserve admissibility.

Apply the finite-complexity prime-pattern asymptotic of [Green–Tao](https://annals.math.princeton.edu/2010/171-3/p08), with the [Green–Tao–Ziegler inverse theorem](https://annals.math.princeton.edu/2012/176-2/p11) and [Green–Tao Möbius orthogonality](https://annals.math.princeton.edu/2012/175-2/p03). In the two fresh progression variables the slopes remain pairwise nonproportional. In a box [X,2X]² the forms are positive of order X (for the fixed word and buffers). The prime count is asymptotic to a positive constant times X²/(log X)^n; prime powers do not affect this count, since a fixed form taking prime-power values contributes O(X^(3/2)log X) lattice points at most. For large X all guarded values are larger than their fixed divisors, so are composite. This proves the claimed realization for every word, including the entire 2^(m−1) family at length 4m, one fixed word at a time.

The crucial cost is that the total span grows with Q, while the guards cover only finitely many named offsets from the marked primes. The argument cannot hold Q fixed (the prime forms would become parallel), nor does it fill the growing interiors with composite guards. The [consecutive lift by Dickson](https://github.com/eliottcassidy2000/abstract-structures/blob/6b41d7c168a7fbe14730c665de391c36ede735c7/research/gilbreath-two-return-words-admissible-at-every-prime.md) addresses exactly the step this theorem leaves open.

## Checked examples with B=3

- `+--+`, Q=15: 14699, 14759, 14821, 14851, 14879, 14939. The first marked interval has 8 extra primes.
- `++----++`, Q=5985: 1640741, 1664681, 1688623, 1724537, 1760449, 1784389, 1808327, 1820293, 1832261, 1856201. The first marked interval has 1656 extra primes.

Trial division checks both the marked primes and each of their six buffered neighbors. These are examples, not earliest-start claims.
