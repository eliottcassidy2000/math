# Asymmetric quinary seam: five vertices per digit; universal ternary ramification

The [four-register mixed-line compiler](https://github.com/eliottcassidy2000/each-problem/commit/aa5277d5581f9bd946672e0ccf72e832335cf3f2) supports arbitrary physical ordinal blocks. The coprime-stock seam has a genuine all-order obstruction at 3, and a substantial new asymmetry at 5: the right shore need not decode any digit, it only has to supply a large Hamilton divisor and a unit contact stock.

**Theorem.** For every s>=1, every residue modulo 5^s is attained by a strongly connected tournament on
```
6 ceil(s/2) + 10 ceil(s/5) + 5 = 5s+O(1)
```
vertices. The six-site left founder has Hamilton count 25, 25 complete U residues, and W=304; the fixed ten-site right founder has Hamilton count 3125 and W=79472. This improves the symmetric base-five construction's 8 vertices per digit. It is an actual residue constructor, **not** exact attainment of every integer.

## 1. The universal mod-3 relation, with its next jet

Write W_m for the sum of products of Hamilton counts over all ordered m-way partitions of the tournament vertices, permitting empty parts, and h=H(T). The odd-cycle packing formula gives
```
h = sum_P 2^|P|,
W_m = sum_P 2^|P| m^(n - sum_(C in P) |C| + |P|).
```
Each selected directed odd cycle must remain in one part and contributes one color choice; every uncovered site chooses independently. If 3 does not divide m, the exponent shift -sum |C|+|P| is even, so W_m=m^n h modulo 3. If 3 divides m and n>0, every exponent is positive, so W_m vanishes modulo 3. Thus for every m, 3|h implies 3|W_m. No increased number of shores can produce an h-divisible-by-3 coprime register.

At m=2 there is an exact first ramified jet modulo 9. Put j(P)=sum_(C in P)(|C|-1)/2. Then
```
W_2 / 2^n = sum_P 2^|P| 4^(-j(P))
           = h - 3 sum_P 2^|P| j(P)  (mod 9).
```
Here division is by a unit modulo 9; the last equality uses 4^(-j)=1-3j mod9. The correction is a signed first length moment; unmarked parity alone cannot predict higher 3-adic valuation. For instance the five-site masks (16,1,3,7,14) have (h,W_2)=(9,84), whereas (16,9,3,5,14) have (15,108). The first loses one 3-adic digit and the second gains two; even mod9 equality is not universal. This is consistent with the more general ordered split obstruction in [Shannon's composite-radix bank](https://github.com/eliottcassidy2000/each-problem/commit/00f1f2e1b03c4e805451cc845e4a517bee8c971c).

## 2. Two independent physical founders

For a block B with root x, use h=H(B), W=sum_(A disjoint C=B) H(A)H(C), U=sum H(A)R(C), V=sum L(A)H(C), D=sum L(A)R(C), L0=L(B), R0=R(B). Here L(A) counts paths ending at a vertex beating x and R(C) paths starting at a vertex beaten by x. These are the four-register compiler's exact named stocks. Empty H=1, L=R=0.

The left six-site founder, row masks (50,8,3,5,14,30), has h=25, W=304. Its root-start weights by named vertex are (42,28,34,29,60,86). Therefore U for root-out mask b is their selected sum. A complete digit bank for residues j=0..24 is
```
mask: 0,5,17,2,7,13,25,10,15,4,16,21,6,12,23,29,14,1,31,20,3,9,22,28,11
U:    0,76,102,28,104,105,131,57,133,34,60,136,62,63,164,165,91,42,193,94,70,71,122,123,99
```
Each U is j modulo 25.

The right ten-site founder, row masks (436,821,128,503,836,84,7,626,228,365), has h=3125=5^5, W=79472. Give it mask zero (every vertex beats x); then R0=0, L0=h, U=D=0 and V=W-h=76347. Both blocks have W a unit mod5, and on the right V+W is also a unit mod5.

Two smaller alternative right founders found in the same exact subset DP search:
- seven sites: row masks (58,20,97,54,68,82,11), h=125,W=1576;
- nine sites: row masks (454,112,474,163,9,213,408,274,58), h=1875,W=32028.
The ten-site founder gives the best vertices-per-divisibility-digit of these three (2), although not the smallest W. No global minimum-stock claim is made.

## 3. Asymmetric strong seam construction

Take a=ceil(s/2), b=ceil(s/5), Q=5^s. Use the ordinal line with the following old blocks from left to right:
1. a singleton beaten by x;
2. a variable six-site blocks, one root mask for each base-25 digit;
3. a singleton beaten by x (left seam);
4. a singleton beating x (right seam);
5. b fixed ten-site blocks with mask zero;
6. a singleton beating x.
The additional root x is the fifth site outside those blocks. The two endpoint singleton relations ensure the whole tournament is strong: x can reach every old vertex through the first site, and every old vertex can reach x through the last site.

Group 1-3 into A and 4-6 into B. Then h_A=25^a and h_B=3125^b are divisible by Q. Since the last site of A is beaten by x and the first site of B beats x, L_A=R_B=0 regardless of internal contacts. The exact two-shore identity is
```
H = D_A h_B + h_A D_B + U_A V_B + L_A R_B + h_A L_B + R_A h_B.
```
Therefore H=U_A V_B modulo Q. On the left, before the seam singleton,
```
U = 304^a + sum_(i=1)^a 25^(i-1)304^(a-i) U_i.
```
Since 304 is a unit modulo 25 and each U_i covers a full digit, this selects every residue modulo 25^a inductively. Appending the seam singleton changes U_A to 2U+h_A, so it still covers every residue modulo Q.

On the right, using V_AB=h_B V_A+W_A V_B, the b fixed blocks plus terminal singleton give V congruent to 79472^(b-1)*(76347+79472) mod5. Prepending the seam singleton multiplies this by 2 mod5. It is nonzero, so V_B is a unit modulo Q. To obtain any target t mod Q, choose U_A=t/V_B modulo Q. This solves all mixed-width targets in one actual family, not just an abstract coefficient equation.

## 4. Reproducibility

For either named founder, compute subset DP
```
start(S,i)=sum_(j in S\{i}, i->j) start(S\{i},j)
start({i},i)=1
H(S)=sum_i start(S,i), H(empty)=1.
```
The root-start weights are sum_(S containing i) H(complement S) start(S,i). For end stocks use the reversed arcs. This reproduces h,W,U masks above exactly. The right witness was obtained by a deterministic xorshift search for h divisible by 5^5 and W unit; its proof is the displayed row masks and the finite subset recurrence, not the randomized search itself.

A literal BigInt seam replay selected 200 targets per s=1,...,20 (4,000 total), computed base-25 mask choices successively with modular inverses, and evaluated H by ordinal block stocks, including both seam and endpoint singleton contacts. Every H mod 5^s matched its prescribed target. To reconstruct the full recurrence, for a running block tuple (h,W,U,V,D,L,R) and next (h',W',U',V',D',L',R') use
```
h_new=h h', W_new=W W',
U_new=W' U+h U', V_new=h' V+W V',
D_new=D h'+U V'+h D'+L R',
L_new=L' h, R_new=R h'.
```
Then H of the root-added tournament is D_new+L_new+R_new. All quantities count literal paths or allocations.

## Archive connections

- [Golden first ideal split](https://github.com/eliottcassidy2000/math/commit/56fcfe2b97e835e3191830498b74c4c31c7ba185): a conductor can forbid a local type entirely; the ternary slot forbids a coprime-stock seam while other prime digits freely separate.
- [Sublinear mixed-line exact membership](https://github.com/eliottcassidy2000/math/commit/f6c151f185598a39494c179360d9236d6a5c457f): inversion of a scalar height is a fundamentally stricter target than a residue selector.
- [Cube second homology](https://github.com/eliottcassidy2000/math/commit/967b46d2b37710f296c1ba2fa38c7b6ee8a718e9): spectator order can be removed only after a literal relative boundary relation; similarly seam spectators here cancel named endpoint stocks, not arbitrary nuisance coordinates.

Future task: optimize the fixed right divisibility stock separately from the entropy-bearing left digit stock, and price exact height. No general Chan–Pak conclusion.
