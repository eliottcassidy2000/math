# Full binary spectrum for folded paths, with a full-count congruence

This gives a construction from the [owner tournament reduction](https://github.com/eliottcassidy2000/math/blob/b3553b41fb00dcace92ba21724d90401c83b17cf/research/riemann-chan-pak-mirror-path-owner-tournament.md). It separates an exact realization theorem for the mirror-fixed count from the actual Chan–Pak count, which has a strict arithmetic obstruction in the very same family.

## A nested family with independent switches

Make m mirror pairs (a_i,b_i), numbered from outside to inside. For i<j, require a_i to beat both members of pair j and both members of pair j to beat b_i. Inside pair i choose either a_i→b_i (bit zero) or b_i→a_i (bit one). Fix any bit for the innermost pair. The map a_i↔b_i reverses every arc. The owner tournament is transitive.

Let M be the number of literally mirror-fixed Hamilton paths, where the mirror acts together with reversal. In a half-order a strict local minimum of the pair labels is impossible: both tests are on that pair, and the incoming edge needs b_i while the outgoing edge needs a_i. The orders without a local minimum increase to the maximum m and then decrease. The purely increasing order always contributes one lift. If the order ends by decreasing to j<m, the only doubled test is at j, where the incoming arc asks for b_j. The middle arc passes iff the switch at j is one. When it passes the peak m is free and all other pair choices are forced. Such half-orders are obtained by placing any subset of j+1,…,m−1 on the decreasing arm, with all labels below j necessarily on the increasing arm. Consequently

    M = 1 + Σ_{j<m} bit_j · 2^(m−j).

Thus each odd integer from 1 through 2^m−1 occurs exactly once among the 2^(m−1) switch words, with innermost arc fixed. This is an explicit construction: read the binary digits of (M−1)/2 from the inside out. It does not realize arbitrary full path counts.

## Exact full count via ordered path covers

For a tournament T let F_T(k) count ordered k-tuples of vertex-disjoint directed paths, empty slots permitted, covering all vertices. In particular H(T)=F_T(1). Start with the innermost pair (F(k)=k²). A wrapper places a→T→b outside the current tournament. Its sign chooses the arc a→b or b→a. The two operators on F are

    A F(k) = k² F(k)
    B F(k) = k² F(k) + k (F(k+1) − F(k−1)).

For A, independently put a at a slot's beginning and b at a slot's end. For B, these same placements are legal except when both use the same empty slot, giving the subtraction kF(k−1). All other possibilities use the consecutive arc b→a in one slot: cut that slot into the two path slots on either side of this arc to obtain kF(k+1). This treats separately the case in which no comparison is imposed across the cut.

There is an exact monotonic comparison: switching any bit from zero to one strictly increases the full count, even after applying arbitrarily many outer wrappers. In the monomial variable k, both operators preserve nonnegative coefficients on positive even powers, and B−A maps each such monomial to a nonzero polynomial with nonnegative coefficients. Strict monotonicity does not give a binary place ordering: at m=5 the full count at M=15 is 389, but at M=17 it is 257.

## A mod-16 separator

Write F(k) as a polynomial in x=k². The operator A multiplies by x. On x^r, the extra term of B is

    k((k+1)^(2r) − (k−1)^(2r))
    = 2 Σ_{j=0}^{r−1} binom(2r,2j+1) x^(r−j).

Every odd-index binomial there is even (compare (1+z)^(2r)=(1+z²)^r mod 2). In particular once there are at least two pairs the coefficient of x is divisible by 4: A makes it zero and B's extra term has every coefficient divisible by 4. At k=2, all higher powers of x=4 vanish modulo 16, and so does that first coefficient times x. Therefore all wrappers after the second pair preserve H modulo 16, since A preserves it exactly and B adds F(2) (F(0)=0). At the second pair H=1 or 5. In summary,

    H ≡ 1 (mod 16) if M ≡ 1 (mod 4),
    H ≡ 5 (mod 16) if M ≡ 3 (mod 4).

The family can realize a mirror count of 7 or 21, but its full count cannot even be 3 modulo 4. To use folding as a Chan–Pak construction one must change the cross-pair polarities or change the owner tournament, not just add nested seam switches.

## Replay (inside-out mask)

```js
function full(m,mask){
 let f=Array.from({length:m+2},(_,k)=>BigInt(k*k));
 for(let j=0;j<m-1;j++)
  f=f.slice(0,-1).map((x,k)=>BigInt(k*k)*x+
    ((mask>>j&1)&&k ? BigInt(k)*(f[k+1]-f[k-1]) : 0n));
 return f[1];
}
if(full(5,7)!==389n || full(5,8)!==257n)throw Error("seam order");
for(let m=2;m<=10;m++)for(let s=0;s<1<<(m-1);s++)
 if(full(m,s)%16n!==BigInt(1+4*(s&1)))throw Error("residue");
```
