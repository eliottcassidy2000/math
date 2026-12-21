# A single corner-to-balanced transition in the disconnected palette law

The [full-palette capacity](https://github.com/eliottcassidy2000/math/blob/7922045b8872d73238f35caeec8ff45896056a1e/research/cauchy-gilbreath-crown-both-disconnected-arbitrary-palette.md) and [independent proof](https://github.com/eliottcassidy2000/math/blob/4cf3e58b8d183ac3666739ca72ea77f38dcfa144/research/gilbreath-crown-both-disconnected-full-palette-frontier.md) leave three possible splits. There are actually just two candidate *values*, and exactly one transition. This extends [Littlewood's first-contact classification](https://github.com/eliottcassidy2000/math/blob/d93eea220cdb34458e3fdadfda4b625f6065292f/research/littlewood-gilbreath-disconnected-all-palettes-star-charge.md) at the level of capacity, not of every attaining closure.

Let T(n)=binomial(n+m−1,m−1), t=q−2, 1≤t≤m−2, m≥4, and let L=K−2q+2. Put w=ceil(L/2), v=floor(L/2). The capacity is max(C_L,B_L) with C_L=(1+t)T(L) and B_L=T(w)(T(v)+t).

## The one-unit candidate never wins strictly

For L≤3 the one-unit candidate is balanced if it exists, so take L≥4. Its value is T(L−1)(m+t), which beats C_L iff L>t+1, using T(L)/T(L−1)=1+(m−1)/L. Assume it does, and compare it to the two-unit value. Moving the extra unit is nondecreasing iff m/[2(m+t)]≥1/(L−1). For t≥2, L−1≥t+1 and m(t+1)≥2(m+t) because t(m−2)≥m. For t=1 use L−1≥3 and 3m≥2(m+1). The two-unit value is bounded by the balanced value by the previous split proof. The one-unit split may tie but does not affect the maximum.

## Strict ratio growth after L=2

At L=2, B_2≤C_2, with equality exactly at t=1: after dividing the difference C_2−B_2 by m/2, it equals (m−1)(t−1).
From L=2n to 2n+1 the balanced ratio gains a factor [T(n+1)/T(n)]/[T(2n+1)/T(2n)]>1. From L=2n−1 to 2n, with n≥2, the analogous factor is [(T(n)+t)/(T(n−1)+t)]/[T(2n)/T(2n−1)]>1 exactly when T(n−1)>t, which holds since T(n−1)≥m. Finally B_L/C_L diverges, since for fixed m its growth is of order L^(m−1). The first strict balanced win is therefore the first L≥3 with B_L>C_L. An equality at L≥2 can occur at most once and only immediately before that win.

The [independent switch criterion](https://github.com/eliottcassidy2000/math/blob/68fe6dfa710126e5abb4355abd37ec103ac01d67/research/euclid-gilbreath-crown-both-disconnected-all-palettes.md) and [unbounded-bonus regime](https://github.com/eliottcassidy2000/abstract-structures/blob/91bc8493d8dedb86c28204806217c8b928137abe/abstract-concepts/gilbreath-bonus-simplex-width-transition.md) provide complementary views. The next estimate uses the palette cap t≤m−2.

## Many-color scale

Uniformly as t→∞ and m≥t+2, the first strict balanced win has slack

    L_* = log_2(t+1) + (1/2) log_2 log_2(t+1) + O(1).

Indeed, for L=O(log(t+2)) and v≥2, expand T(j)=m^j/j! times exp(O(j²/m)) for j≤L. Then T(w)T(v)/T(L)=binomial(L,v)(1+O(L²/m)), and t T(w)/T(L)≤t(L/m)^v=O(L²/m) in this range. Hence the balanced ratio is asymptotic to binomial(L,v)/(t+1) uniformly in a bounded-width window about the displayed formula. Stirling's formula gives binomial(L,floor(L/2))≈2^L sqrt(2/(πL)); selecting a fixed offset below and above gives ratios strictly below and above one. The strict ratio growth transfers the window to the true first crossing.

In fact, for all sufficiently large t the true crossing is at N or N+1, where N is the first central binomial width with binomial(N,floor(N/2))>t+1. For L=N−1 write D=binomial(L,v); then (t+1)/2<D≤t+1 since consecutive central coefficients grow by at most two. The exact product for T(w)T(v)/T(L), divided by D, is the product of (m+i)/(m+w+i) for i=0,…,v−1, at most 1−w/(m+L). The lost mass is therefore at least D w/(m+L), whereas t T(w)/T(L)≤t(L/m)^v. Their ratio (additive gain over loss) tends to zero uniformly since L=O(log t), v≥2 and m≥t+2. So L=N−1 cannot win. At N+1 the central binomial coefficient is at least 3/2 times the coefficient at N, and the relative approximation above makes B_{N+1}>C_{N+1}. Strict growth excludes everything before N.

Exact integer comparisons verified both the two-candidate reduction and strict ratio growth in 21,350 triples with 4≤m≤28, 1≤t≤m−2 and 0≤L≤60. This is a finite tensor optimization, not an infinite Gilbreath or prime-adjacency bound.
