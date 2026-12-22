# First three-split alias at ten transitions: exact deficit 34

[Euler's equality theorem](https://github.com/eliottcassidy2000/math/blob/68e14561f86f93ce3a2e9cfa2e7a03f89ace31a5/research/euler-gilbreath-equality-two-split-alias-and-block-rigidity.md) and [eight-transition compiler](https://github.com/eliottcassidy2000/math/blob/f15bbaacd47a1a455bdbe17bce2b79d655fea162/research/euler-gilbreath-eight-transition-threshold-pair-compiler.md) close the first two-split alias. The next genuinely different question is when three distinct transition splits can fail. For T=10 the exact first deficit is δ=34 (q=19), and 59 marks suffice, even when every isolating cut is required to pass.

Let u=9, M=K−10, δ=K−d, R=M−δ, q=δ−15, s=M−2δ, b=R−8, d≥18. A failed split with l ordinary transitions opposite ground has outside-transition crossing budget q_l+s. Here l=3,5,7 have q_l=q,q−6,q−4 respectively. We use the [two-cut quadratic type bound](https://github.com/eliottcassidy2000/math/blob/2c0cabae13e9c0b9dd7c58184462339ede4012c9/research/gilbreath-sharp-transition-split-recovery-two-cut-quadrants.md): if two different splits fail, δ≤q_l+q_(l'), and if all four row types appear then 2δ+s≤q_l+q_(l').

Suppose q≤18. If q<0 there are no mixed failures. Otherwise δ=15+q, so any pair involving l=5 or l=7 would require 15+q≤2q−4, impossible. Therefore any three distinct failed splits must all have l=3. Two distinct overlapping ordinary triples give all four row types (their union has at most five of the nine rows). The four-type bound would require 2δ−q≤2q, because a failed cut forces s≥−q. This would imply q≥30. Thus all three failing triples must be disjoint, exhausting the nine ordinary rows.

## Three cut budgets and the missing fourth block

Label the neutral columns by their three opposite-shore membership bits. Let z_i be the size of the exact single-bit region e_i for the ith triple, and w=M−z_1−z_2−z_3 (all other regions). A row of triple i can purchase freely in all three cuts only inside z_i; every other bought contact costs at least one. Its total across the three cuts is at least (R−z_i)_+. There are three ordinary rows of each type. Ground's b bought lifts are free across all three cuts only at neutral columns of type 000, a subset of the w sites, giving at least b−2w further crossings (a signed lower bound).

Sum these lower bounds. Using 3a_+≥2a for every real a,
```
crossings across the three cuts
 >= 3 sum_i (R−z_i)_+ + b−2w
 >= 2(3R−M+w)+b−2w
  = 5R−2δ−8.
```
The three failure budgets sum to at most 3(q+s)=3(R−15). Hence 2R≤2δ−37, or equivalently 2q≥37+2(R−15). A failed cut requires R≥15 because s≥−q. Therefore q≥19, contradicting q≤18. This proves the exclusion at every smaller deficit, independently of layout or isolating cuts. The key additional cost is ground's bought lifts: although they did not matter for the two-cut bound, they cannot be free on any ordinary triple's private region.

## Exact first witness

Take δ=34, q=19, R=15, M=49, T=10, K=59, d=25 and b=7. Split ordinary rows into three triples P_1,P_2,P_3; give each triple its own 15 neutral sites Y_i. Four more sites X are bought by no ordinary row. Ground buys seven of their eight physical lifts. Put the order on the circle as
```
g, P_1,Y_1,X,P_2,Y_2,P_3,Y_3.
```
All transition–transition contacts are bought with required multiplicities. Every ordinary row buys exactly its own neutral block. Each interval P_i,Y_i has zero neutral crossing purchases and fixed transition crossing bill (6+2)3=24, one below d. All ordinary isolating increments are nonnegative (each visible column has three ordinary contacts and the four others have only ground contacts). The ground-only sites X lie in an interior gap touching no ground, so its tested prefixes are also nonnegative. Literal enumeration of all odd-transition intervals gives isolating minimum 25 and exactly three mixed failures of weight 24, with different transition triples. Thus 34 is the exact first deficit for three distinct failed transition splits at T=10. This is not a general claim for other values of T.

Archive transfers: [Hofstadter Q rebound transfer](https://github.com/eliottcassidy2000/math/commit/c42f9a9f1a25780eca1bfa9d522cfe1c3b6cf6a4) suggests charging the side effect of a third witness rather than repeating the two-witness argument; [the Pollock taller-center envelope](https://github.com/eliottcassidy2000/math/commit/945edceb0242d9b363fe5ba27d2b7a56fea62cf6) suggests optimizing the common block after separating the two side quotas; [the guarded Turing tape chord-edit compiler](https://github.com/eliottcassidy2000/math/commit/fff9930459e1c9ab223e63611e0635954f6c2209) suggests placing the small exceptional register between the blocks so neither of the outer boundary scans reaches it. All results concern latent interval banks, not actual prime gaps.
