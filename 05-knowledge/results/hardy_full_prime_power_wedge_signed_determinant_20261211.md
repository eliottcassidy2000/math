# Nonunit rows repair the signed wedge over every prime power

In the [unit-only sign tile](hardy_eighth_wedge_sign_class_number_rank_20261211.md), a power-of-two modulus loses half the rational character directions. Surprisingly the *full sign wedge* restores every direction, once zero and the even tie are retained as separate flags rather than counted as positive/negative signs.

For M=p^e>2 take all indices 1≤a<M/2, not just units. Let E(a,b) be +1 if the centered product is strictly positive, −1 if strictly negative and not the tie, and 0 if it is zero or the even tie. In particular E is reconstructed from the binary negative bit and the zero/tie flags, whose support is determined by the addresses. It is not the single raw negative bit matrix modulo 2.

**Theorem.** E is nonsingular over Q for every prime power. For each primitive odd character χ of conductor p^f≤p^e, write r=e−f and
```
s_f(χ) = sum_(1≤a<p^f/2, gcd(a,p)=1) χ(a).
```
Then
```
|det E| = product_(primitive odd χ, f≤e) p^[r(r+1)/2] · |s_f(χ)|^(r+1).
```
The product is over characters individually. There are no odd characters of conductor 1 or 2.

## Valuation layers and the reversal anti-diagonal

Row a=p^i u has unit address u modulo p^(e−i) chosen up to sign, and column b=p^j v is similar. Replace column unit addresses by inverse representatives, correcting their signs; this is a signed permutation separately on each layer. At i+j<e the entry becomes the centered sign of uv^(-1) at modulus p^n, n=e−i−j. It vanishes identically if n=0, and also for n=1 at p=2 because the only unit residue then is the even tie.

At each layer use the odd character basis of its unit group, identifying characters by their lift to modulus p^e. The row and column changes are the same after inversion, so they do not introduce a determinant factor. For a fixed primitive χ of conductor p^f, the character appears on layers 0≤i≤r. Range over column addresses v modulo p^(e−j); reduction to p^n has p^i lifts per unit. Character orthogonality on its kernel kills the factor unless n≥f. Otherwise the coefficient of the character on layer i is p^i s_n(χ), up to a uniform conjugation of all character labels. This is just the unit convolution calculation applied to the reduced modulus; the half-system of representatives introduces no extra factor, because the two opposite terms agree after the odd character is included.

On the anti-diagonal i+j=r, the reduced conductor is p^f. The half-sum s_f(χ) is nonzero by the earlier wedge result: for odd p it is a nonzero doubling factor times the primitive Bernoulli number; for p=2 primitiveness gives χ(1+2^(f−1))=−1, so the half-sum is −2 times that number. Entries on the far side i+j>r vanish. Thus the determinant of this character block is the product along its reversal anti-diagonal in absolute value, giving the formula.

Actually the two parities have different internal block geometry. For odd p and n≥f, the imprimitive weighted sum normalized by p^n is exactly its normalized value at f, since there is no new Euler factor, and χ(2) is unchanged. Hence s_n=s_f: the block has constant half-sum with geometric row factors on the whole anti-triangle. At p=2, for n>f, χ(1+2^(n−1))=+1 so the half-sum vanishes. Its block is **only** the scaled anti-diagonal. This shows precisely how a character missing from the deepest unit corner reappears on paired nonunit rows and columns. The wedge's arithmetic rank repair is independent of any choice of Hamilton spine.

## Exact samples

Fraction-free integer elimination on the directly constructed full signed array gives:
```
M       3  4  5  7  8   9   16    25       27      32
|det|   1  1  2  4  4  12  512  1049600  4727808  134217728
```
For example at M=16 the unit sign tile has only two contributing odd characters, but the full signed array, of dimension seven, is nonsingular: conductors 4, 8 and 16 contribute three, two and two directions. The unit binary sign tile from the adjacent-layer note is not replaced by this full signed statistic.
