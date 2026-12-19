# Rule 126: the Stern and Pascal counts are opposite margins

The [fixed-column Stern formula](https://github.com/eliottcassidy2000/math/blob/d95f903cfe5f70395b598437d860a3cc3837baaf/research/hardy-rule126-stern-hyperbinary-fixed-column-counts.md) has a simple dual. Take the public single-cell Rule 126 orbit in any dyadic time block whose length L exceeds K−1, with K=2^m. Look only at columns 0≤x<K. For backward time offset d from the last row of the block, the exact number of live columns in this panel is
    
    2^(m−popcount(d)),    0≤d<K,
    
and zero for larger d. Thus there are exactly 3^m live cells. A uniform live cell has **independent binary digits of d, with chance 1/3 of a 1 in each position**. The expected backward offset is (K−1)/3. This is the Pascal/Sierpiński population law read as a time marginal of the panel whose column marginal is Stern.

## Exact reflection and limiting joint measure

The earlier disjoint-bit test says each live cell is uniquely x=d+2q+ε with q & d=0 and ε∈{0,1}; here d and q are m-bit words. Fix d and allow all q and ε before restricting x. Complement every free bit of q in the complement of d, and replace ε by 1−ε. Then x maps to 2K−1−x. Exactly one of every pair lies in [0,K). So each fixed d contributes half of 2·2^(m−popcount(d)) unrestricted choices. Summing over d proves the exact totals and the digit law.

The same involution gives an exact sampling recipe for the entire joint distribution: choose independent uniform digits (D_j,Y_j) from {(0,0),(1,1),(0,2)}, j=1,…,m, and an independent fair bit ε. Set
```
d = Σ D_j·2^(m−j),    y = Σ Y_j·2^(m−j)+ε,
x = min(y,2K−1−y).
```
Every live cell has exactly two unrestricted preimages, so this is uniform. Consequently (d/K,x/K) converges to the pushforward of the independent ternary digit law by the folding map
```
(D,Y) ↦ (D,min(Y,2−Y)),      D=Σ D_j·2^(−j), Y=Σ Y_j·2^(−j).
```
The time marginal is the biased binary product measure, while the spatial coordinate retains the hyperbinary carry. Exact counts by backward offset were independently checked for m=1,…,12. This is an ordinary fixed public Rule 126 control; no reset or frequency claim is made about Rule 30.
