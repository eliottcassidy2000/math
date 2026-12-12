# Gilbreath: an arbitrarily late failure hidden by the folded modular triangle

**Proved limitation of modular models.** Fix any modulus q. There are two explicit increasing integer tapes starting 2,3,5,7,11, with bounded gaps and no multiples of three after 3, that have identical input residues mod q. One has Gilbreath edge 1 forever; the other first fails at an arbitrarily late prescribed even depth. More strongly, their *entire triangles of normalized odd-tail gaps* agree modulo q up to sign, not just the original numbers or the parity rail. The bad tape is not a sequence of primes, and the result is not a counterexample to Gilbreath. It says exactly what a modular or unsigned matrix approach has to retain beyond these observations.

Use the tilted difference operator (Db)_i=|b_i−b_(i+1)|. After removing the prime 2, start with the odd tape starting at 3, and let b_0,b_1,… be its successive gaps divided by 2. Define b^(t)=D^t b. The true left edge starting at difference row one has X_0=1 and
```
X_(t+1) = |X_t−2 b^(t)_0|.
```
Thus b^(t)_0=0 or 1 preserves the edge, and the first b^(t)_0≥2 is the first obstruction. The [Odlyzko computation](https://doi.org/10.1090/S0025-5718-1993-1192979-9) addresses the actual prime array. The [Chase–Hunter–Tao inverse criterion](https://arxiv.org/abs/2607.08712) highlights long shallow {0,d} blocks. Here we build a single high binary packet that travels in such a block while retaining an admissible residue pattern at the small prime 3.

## Two modularly identical inputs

Take a positive multiple M of 3 and q. On the safe tape set
```
b_0=1, b_1=1, b_2=2, b_3=1, b_4=2, b_5=1, …
```
Its first normalized row is (0,1,1,…), and its second is (1,0,0,…), fixed thereafter. So X_t=1 always. Starting at 3 the odd positions are 3,5,7,11,13,17,19,…, and alternate between the two units modulo three after 3.

Choose any even j≥4. Increase only b_j, which equals 2, by M. This shifts all subsequent entries of the underlying odd tape by 2M, so it preserves every input residue modulo q (indeed modulo 2M), preserves the no-multiples-of-three condition, and all gaps are at most 4+2M. Every ordered modular multiplication-table entry formed from the input numbers is unchanged whenever the relevant denominator was a unit; the unit domains also agree. Modulo three, the entire unit tail and its multiplication table agree even though the eventual edge outcomes differ.

## Exact transport and the invisible carry

The modified first normalized row agrees with the safe first row except for the adjacent pair at j−1,j, which is 1+M,1+M instead of 1,1. In row two its tail on i≥1 consists of zeros except for the two M marks at i=j−2,j. The left entry at i=0 remains 1, since j≥4. On i≥1, subsequent rows use only this two-symbol alphabet {0,M}; divide by M and the update is exactly XOR, or multiplication by the adjacent-incidence matrix over F₂. The leftmost M mark moves left by one site per step without cancellation along the extreme ray: on each earliest predecessor there is exactly one marked input. Thus the first time the modified i=1 reads M is t=j−1.

Until that time the normalized left column was identical to the safe column. At t=j the modified normalized left input becomes |1−M|=M−1, and the actual Gilbreath edge first becomes 2M−3 at t=j+1 (original difference depth j+2). For q=3 choose M=3: gaps are at most 10 and the first failure is exactly 3. This gives arbitrary late failures within a fixed gap cap despite the preserved mod-three wheel.

Even after that first hit, every normalized interior entry i≥1 is a multiple of M, and the normalized column i=0 stays congruent to ±1 modulo M: subtraction of a multiple of M and taking absolute value can only change its sign class. Consequently the *whole normalized triangle* agrees with the safe triangle in the folded residues x∼−x mod M, hence also mod q. This does **not** claim folded agreement for the separate outer edge X after failure. All ordinary parity rows agree whenever M is even, and the original prime-format triangle has its usual odd/even rail regardless. If the modular approach includes oriented comparison marks or actual integer magnitudes, it can distinguish the two tapes; the obstruction concerns discarding precisely that data.

## A concrete next test

Treat a marked {0,M} cone as a linear syndrome over F₂, while the neighboring {0,1} edge contributes a non-module carry at its first physical contact. The same language fits the [archived finite-strip/entry work](https://github.com/eliottcassidy2000/math/commit/8794c17afdb664cb5b5d561a667e3d32d7664fd8) and the marked comparison signs in the current Rule-90 discussion. What is not supplied by this construction is a prime-specific restriction on whether such a packet can be produced from consecutive prime gaps. A concrete next target is to use several genuinely coupled primes of the multiplication table, together with integer carry bounds, to rule out the creation of the exact two-mark packet rather than infer its absence from parity.

Finite replay verified folded agreement and the edge formula on 1,151,745 strip coordinates for M=3,6,15 and even j=4,…,100. The proof of unbounded delay is the exact extreme-ray calculation, not an extrapolation from those cases.
