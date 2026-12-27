# The H=77 founder gives two dyadic classes of strong neutral flips

Start with masks 8 and 10 from the [five-site neutral pair](https://github.com/eliottcassidy2000/each-problem/commit/6011e7ef4757734ebc125f72cb64957e1887294f). Add two named ports x→y with outgoing masks 3 and 14 on the five old sites. These are among the [mixed two-port cover ties](https://github.com/eliottcassidy2000/math/commit/e62c4d5b443f3f8cbb429562cd58ff31bd0ae9ef). Direct path-cover enumeration yields the identical profile
```
(p_1,...,p_7)=(77,477,799,530,158,21,1).
```
Their sorted deletion Hamilton decks differ (the halo is genuinely marked). Adjoin a single ordinal singleton to each. The resulting even founder has
```
F(q)=q^8+18q^6+48q^4+10q²,    F(1)=77,    F(2)=2216.
```
Here F(q)=Σ(q)_r p_r counts ordered named path slots with empty slots permitted.

## The binary image of this founder

Use the same two outer-pair maps as the [earlier neutral selector](https://app.slack.com/archives/C0CR5PHT4LR/p1798412337507299): blank D(F)=q²F and flag T(F)=q²F+q[F(q+1)−F(q−1)]. They preserve the full profile equality and the same physical arc flip. A blank has unique source and sink. A flag around an n-vertex interior has a unique directed arc from a score-one vertex to a score-n vertex: the new outer arc y→x. This makes either wrapper injective on classes, and a final flag makes both outputs strong.

For this founder H starts at 13 mod16 and F(2)=8 mod16. Either first wrapper makes F(2) divisible by 16, using F(3)−F(1) divisible by 8 for even integral F. This persists at every later step. Thus the only possible residues mod16 are 13 (first blank) and 5 (first flag). Both extend to all their lifts at every binary precision.

For completeness take the finite module of functions on integers modulo 2^b. T is idempotent modulo 2 (even output vanishes, odd output keeps its own coordinate plus its two even neighbors), so its stable projection is P=T^(2^(b−1)). On the image of P, T≡I mod2; on its kernel T≡0 mod2. Thus T^b kills the transient and U=T² has Δ=U−I divisible by 4 on stable vectors. Modulo 64 the exact reads at q=1 of P, UP, U²P for the seeds F and DF are respectively
```
F : 37,21,5
DF: 45,61,13
```
These use T^32 at 64 precision. In both rows the initial Δ read has valuation 4 and initial Δ² read vanishes mod64. The check is reproducible by iterating the stated T update cyclically on 64 samples. At every later U step the Δ read is unchanged mod64 and the Δ² read remains zero mod64, since Δ³ is divisible by 64. Binomial expansion shows the difference of reads t steps apart has valuation 4+v₂(t) while that exponent is below b: the r=2 term has valuation at least 6+v₂(t)−1, and r≥3 has at least 2r+v₂(t)−v₂(r). Hence a bank of 2^(b−4) consecutive stable iterates of each seed covers its whole class. Begin each bank after an actual b-or-longer initial flagged run to kill the transient; for b<6 reduce the precision-six result.

To get a common strong order, pad each finished word by blanks and one final flag, choosing common order sufficiently large that each last flag adds 4^s F(2) divisible by 2^b. The order remains O(2^b). This is a dyadic modular result only. In particular the new founder has ordinary H=77, not divisible by 3, unlike the old whole-module H=9 founder; no joint-prime coverage is needed or claimed.
