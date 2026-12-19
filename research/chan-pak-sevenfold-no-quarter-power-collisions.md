# No sevenfold apex collision attains the quarter-power convergence order

Let B(v)=22(v+1)+9g(v), Q=d²/v for a collision B(v+d)=B(v), and Q*=81/124. The [base-four height law](https://github.com/eliottcassidy2000/math/blob/c9fb47edaa301da19550379831d3b4bb6772b49a/research/chan-pak-sevenfold-collision-base-four-height-lock.md) gave Q−Q* ≫ v^(−1/4). In fact
```
v^(1/4) (Q−Q*) → +∞
```
over all collisions with v→∞. In particular the [four phase-dependent coefficient floors](https://github.com/eliottcassidy2000/math/blob/8ba281872f3aeb0c92cddc6524b0ce1aa8ceda3b/research/euler-chan-pak-sharp-collision-unbalanced-cost.md) cannot be attained. This leaves open whether the gap has a better power bound.

## Use the entire carry, not just the compulsory digits

Assume along some sequence Q−Q*=O(v^(−1/4)). By the unbalanced-cost result, with h even and s the common low-bit width, h,s→∞, s−h=O(1), and the reduced reversal agrees up to position 2h−O(1). Put P=2^h, r=2^s, and let S be the *first* bit position above h+2 at which the smaller stripped address does not have a one and the larger stripped address a zero. Their difference 6P+3 guarantees the first such pair is (0,1): after stripping the initial parity bit the digit sums 1−a_i+b_i first deviate from the gap digits by +2. It is finite, and S≥2h−O(1). Thus for L=2P, X=2^J with J=S−h−2≥h−O(1), both stripped addresses have one **common** prefix t above S, and their respective (S+1)-bit suffixes are
```
A=2^S−2−uP,   A'=2^S+1+(6−u)P,   u∈{0,2,4,6}.
```
Euler's proof fixes the two distinguished positions but not their assignment to the two suffixes; all four assignments are needed.

The reversed integer gap in width S+1 is 3(X+1). For the apex recurrence, the suffix correction C=g(A')−g(A)+1−(6P+3) is −3P−3X/2+c₀ with c₀=−4,−2,−2,0 respectively. Here is a direct table of g(A)−2^(S−1), g(A')−2^(S−1), obtained by stripping trailing ones or using g(y·2^i)=g(y)+y(2^i−1)+[y odd]:
```
u=0:  1,                  3P−3X/2−1
u=2:  −P+X+1,             2P−X/2+1
u=4:  −2P+X/2+1,          P−X+1
u=6:  −3P+3X/2−1,         1
```
The split boundary contributes −η for η=[t odd]. The physical collision therefore requires
```
18(X+1)t = 62(L+1)r − 9(L+X) + 6(c₀−η).
```
In particular X+1 divides N=62Lr+62r−9L+K, where K=9+6(c₀−η) is odd and bounded.

## Exclude both possible scale separations

**Bounded J−h.** Pass to a subsequence with the two integers a=h+1−J and b=s−J fixed. Modulo X+1 replace L by −2^a and r by −2^b, clearing any fixed powers of two. Since X+1 tends to infinity, the fixed dyadic number
```
(2^a−1)(62·2^b+9)+18+6(c₀−η)
```
must be exactly zero. The product would have to be one of 12,6,0,−6,−12,−18. For a≠0 and b≤−2 it is not integral (its reduced denominator has positive 2-adic valuation). If b≥0 and a<0 it is likewise nonintegral; for b≥0 and a>0 it exceeds 12. If b=−1 the factor is 40: for positive a it is too large, and for negative a the magnitude is at least 20. The only remaining case is a=0 and c₀−η=−3. But L=X gives exactly t=31r/9−1, not an integer.

**J−h tends to infinity.** Pass to a subsequence with j=s−h fixed. Set e=h+1+s; then N=62·2^e+(62·2^j−18)2^h+K, with A₀=62·2^j−18 nonzero. If e≥J then e<2J for large h, and reduction yields the odd integer −62·2^(e−J)+A₀2^h+K, of magnitude o(X). If e<J and J−e tends to infinity, the unreduced N itself is odd of magnitude o(X). Finally, if e<J with q=J−e fixed positive, write 62=q₀·2^q+R with 0≤R<2^q. Modulo X+1 the representative is R·2^e+A₀2^h+K−q₀. For R>0 the leading term has positive proportional distance from both endpoints 0,X while the correction is o(X). If R=0 then q=1 and q₀=31; the surviving A₀2^h+K−31 is nonzero and o(X). None is divisible by X+1.

Since J≥h−O(1), these cases cover every subsequence, and contradict existence at the quarter-power order. The proof prescribes no numerical search cutoff: the obstruction is the exact marked congruence at the full carry. It concerns equal counts in this synchronized bank, not general Chan–Pak coverage.
