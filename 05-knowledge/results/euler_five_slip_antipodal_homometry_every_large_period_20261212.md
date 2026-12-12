# Five slips are necessary and sufficient for antipodal homometry

Follow-up to the [odd transition mask](https://github.com/eliottcassidy2000/math/commit/1f35cac59dbfd95675bee4f416b41976212fd31a) and [quartic antipodal probe](https://github.com/eliottcassidy2000/math/commit/d818ef245f273c8362c401807993f55ea80aff23).

Let a sign word s on Z/(2L) satisfy s(j+L)=-s(j). Its discrete derivative has values 0 and ±2 and alternates signs at its slips. There are an odd number of slips in a half-period. Their consecutive positive gaps, including the closing gap, sum to L. Their cyclic order specifies the clock up to translation; reversing the order corresponds to reflection.

Let [x]=delta_x-delta_(L-x) denote a signed distance on half-period lags, so [L-x]=-[x] and [L/2]=0. The derivative autocorrelation off zero and the antipode, divided by 8, reports all unordered pairs of slips in the half-period: for positions p_i<p_j add (-1)^(j-i)[p_j-p_i], because a sign pair contributes oppositely at its antipodal mate. The lag-zero coefficient determines the slip count. The derivative deck and original deck determine one another: in Fourier the derivative deck has multiplier |1-exp(2*pi*i*k/(2L))|², nonzero except at DC, and the word has zero mean.

For one slip everything is a rotation. For three slips the signed report is minus the sum of the three single gaps: the only nonadjacent linear difference is the complement of the closing gap. No two distinct gaps can be complementary, since the third is positive. Thus multiplicities are readable, except an L/2 gap that is recovered by subtraction. Three gaps have no ordering ambiguity up to reversal.

For five slips the signed report is F(g)=-sum_i[g_i]+sum_i[g_i+g_(i+1)] with cyclic indices: distances using three or four consecutive gaps are complements of distances using two or one, with opposite signs. This time different maxima and different gap orders can agree.

For positive a,b,c set L=4a+5b+3c, D=c+3a+3b, E=c+b, u=c+2a+2b, t=c+a+2b. Compare gap words
```
X = (a,b,c,D,E)
Y = (a,b,u,c,t).
```
For X the five positive two-gap terms reduce to [a+b]+[E]-[t], because [D+E] and [E+a] cancel. For Y they reduce to [a+b]+[u]-[D], because [b+u] and [u+c] cancel, and [t+a]=[u]. After subtracting the single gaps both equal -[a]-[b]-[c]-[D]-[t]+[a+b]. Yet X has longest run D and Y has longest run u, different by a+b. All signed odd decks vanish; the indicator triple deck is fixed by the pair deck after expanding the centered bits. Thus five is the sharp slip threshold.

There are Theta(L²) parameter triples for every sufficiently large L: take a,b in [1,floor(L/40)], require a+2b=L mod 3, then define positive c. Each dihedral class of X has at most ten presentations, each fixing its parameter triple. Thus there are Omega(L²) distinct unordered ambiguity pairs for each such L. At L=32, (a,b,c)=(1,2,6) gives (1,2,6,15,8) against (1,2,12,6,11). This is a constant-slip obstruction with many shapes at each large period, not just rescalings. On dyadic L the exact quartic packet distinguishes every pair here.
