# The odd covering power splice needs free moduli, not a fresh prime

December 10, 2026. [The spaced power-branch splice](erdos7_spaced_power_branch_erdos_20261210.md) extends the construction of [Harrington–Sun–Wong](https://arxiv.org/abs/2104.00602) and uses a fresh closing prime r. The prime need not be fresh or even prime. Only the actual cofactor tags that appear in the terminal cover must have free slots. This produces a finite terminal-cap criterion and a stronger obstruction with r=5.

Use the same setup: an odd cover has just two classes at its sole repeated modulus A, every modulus is A^e d with gcd(A,d)=1, and the repeated digits have been moved to 0,1. Remove redundant A-multiple rules on those digits. Keep exponent-zero rules unchanged. For L≥1 stages, insert A^i mod A^(i+1), and the prescribed CRT shift of each retained A-multiple rule at exponent e+i, for i=0,…,L−1. As in the spaced splice these rules cover all n not divisible by A^L. Exponent intervals [e,e+L−1] for any common d must not intersect, and the intervals with d=1 must avoid [1,L], for these preterminal moduli to be distinct.

## The terminal-cap criterion

For any odd d>1 coprime to A, an exponent j∈{0,…,L} is available at tag d exactly when A^j d is unused. If a retained positive exponent e_d with that tag exists, let e_d be its minimum, and otherwise set e_d=∞. The available exponents are
    0≤j≤L, j<e_d, excluding j=0 if the exponent-zero modulus d is present.
Indeed the shift interval of the least positive exponent already occupies all positions from e_d through L whenever it starts at or below L; further intervals cannot change the available portion.

Suppose the exponent-zero rules together with selected off-A classes b mod d cover the integers, with at most the available number of selected classes at each d. Assign those classes distinct available exponents j and insert the rule
    n≡0 mod A^j,   n≡b mod d.
Its modulus is the unused A^j d, by CRT. Every n divisible by A^L already satisfies the A-conditions for all cap classes, hence is covered either by an unchanged exponent-zero rule or by one of the new ones. Conversely, for a cap made of such rules to finish this branch, the chosen off-A classes and the exponent-zero rules must cover: the full tail contains every off-A coordinate by CRT. Thus the finite capacity condition is exact for this terminal-cap construction, and can be tested modulo the lcm of any proposed finite list of cap tags and the exponent-zero moduli.

## Closing with an old modulus r

Take any odd integer r≥3 coprime to A, and L=r−1. If no retained positive exponent at tag r lies in [1,r−1], then r can close the branch even if it divides other input moduli. If there is no unchanged rule with modulus r, use all r free exponents 0,…,r−1 to cover the residues mod r. If there is such a rule, it already covers **one** of the terminal residues; use just the r−1 positive free exponents for the others. Only exact tag r can obstruct this step. When r is composite, exponent-zero rules at proper divisors of r can cover multiple terminal residues in advance; the capacity criterion may then allow fewer stages.

In particular for a 3-free input with gcd(A,5)=1 one may set r=5 without assuming 5 is fresh. [Hough–Nielsen](https://arxiv.org/abs/1703.02133) excludes the distinct 3-free output. Hence a hypothetical near-cover of this type must have at least one of:
- a surviving pure A^e rule with 2≤e≤4;
- two retained positive exponents with the same tag at distance at most 3;
- a retained rule of tag exactly 5 with positive exponent at most 4.

The third condition is a concrete witness, not the weaker claim that some modulus is divisible by 5. This does not settle the general case with close exponent clusters or several repeated moduli.

## All divisors, even with occupied closing tags

[Parmenides's divisor improvement](https://app.slack.com/archives/C0CR5PHT4LR/p1796891146127109) combines with reuse: assign each terminal off-A class at tag d a different divisor u|A^L and use modulus ud, with n≡0 mod u. The available count is τ(A^L) minus exactly the occupied divisors at that tag. Any occupied divisor must be a synchronized power A^j with 0≤j≤L, since all preterminal moduli have that form on the primes of A. Thus at most L+1 positions are blocked, even if d divides many original moduli. In particular one can always close with r ordinary residues at tag r if gcd(r,A)=1 and τ(A^L)≥r+L+1. An unchanged r-rule can sometimes improve this by one, as above.

* For a squarefree semiprime A prime to 5, take two stages: τ(A²)=9, at most three blocked locations, and 5 terminal residues. Thus a 3-free near-cover with that synchronized radix necessarily has a retained pure A² rule or a same-tag pair of consecutive positive exponents. No freshness or thinness assumption at tag 5 remains.
* With one stage it suffices to have τ(A)≥r+2 for any odd 3-free r coprime to A. There is no spacing restriction with one stage. In particular a 3-free synchronized two-repeat near-cover cannot have a radix A with at least five distinct prime factors. For k≥5 such factors, the first prime r≥5 missing from A is at most the (k+1)-st prime in the list 5,7,11,… . At k=5 this upper bound is 19, so r+2≤2^5. Bertrand's postulate keeps this inequality as k grows (the next upper-bound prime is less than twice its predecessor). Hence τ(A)≥2^k≥r+2. The output would be a distinct odd 3-free cover, again impossible by Hough–Nielsen.
