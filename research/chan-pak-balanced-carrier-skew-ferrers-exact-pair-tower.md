# Balanced carrier: exact ternary skew quotient and recursively paired consecutive counts

Chan–Pak asks for all odd Hamilton-path counts except 7 and21. The [finite-carrier conjecture](https://github.com/eliottcassidy2000/math/blob/982aa4ff7dd88790aaad96ab0bf1cd4edc1aa95c/05-knowledge/hypotheses/HYP-9722-finite-carrier-conjecture-every-odd-n-from-333-is-a-value-of-one-of-168-digit-quadratic-carrier-forms.md) has explicit two-tape representatives. Its first C3 carrier is
    F(X,Y)=12XY+6X+3Y+3(p(X)+p(Y))+5+2(X mod2)+(Y mod2),
with p(0)=p(1)=0, p(2u+1)=p(u), p(2u)=p(u)+u+(u mod2).
Use the tower idea of a canonical quotient plus a residual marked fiber to organize **exact integer counts**, not just congruences.

## The exact asymmetric carry at a fixed high address

Write X=2^k u+d, 0≤d<2^k. Let R_k(d) be reversal in k bits, allowing leading zeros, and ε=u mod2. Directly unroll the binary recurrence:
    p(2^k u+d)=p(u)+(2^k−1−R_k(d))u+p(d)+ε·[d<2^(k−1)].
For example the coefficient of u is the sum of 2^(k−1−i) over zero bits of d; the parity correction is exactly the next bit at the top of the window.

Choose u=4Y+2, which is even and makes 12Y+6=3u. The carrier becomes exactly
    F(2^k u+d,Y) = F(2^k u,Y) + 3u(d−R_k(d)) + 3p(d)+2(d mod2).
This separates a large **canonical ternary skew register** from the residual signed digit cost. It is a literal bit reversal identity in the carrier, not a claimed inverse of the tournament map.

## Complete skew quotient and all fibers
Let r=floor(k/2), w_i=2^(k−1−i)−2^i, i=0,…,r−1. The skew D=d−R_k(d) is Σ c_i w_i with ternary c_i=b_(k−1−i)−b_i∈{−1,0,1}. These ternary patterns yield distinct D at *every* k. Proof: if two patterns coincide, write their nonzero difference coefficients z_i∈{−2,…,2}. Then
    Σ z_i2^i = 2^(k−r) Σ z_i 2^(r−1−i).
The left is divisible by2^r. At its least nonzero coefficient index j this forces z_j even, hence ±2. In the reversed sum that term dominates all later-index terms by at least2 in absolute value. Therefore the right side has magnitude ≥2^(k−r+1)≥2^(r+1), whereas the left has magnitude ≤2(2^r−1)<2^(r+1), contradiction.

Thus the scalar skew identifies the *entire ternary word*. The fiber of D has precisely 2^(# zero c_i + [k odd]) raw addresses: nonzero ternary symbols fix the two bits, zero symbols leave a common bit free, and the center bit if present is free. The lost bits are exactly the self-converse directions. This is a proved tournament-tape analogue of the marked automorphism tower's canonical quotient and residual center, not a coarse dimension analogy.

## Zero-skew fiber gives exponentially many exact consecutive pairs
Zero skew means d is a palindrome. Complementing a k-bit palindrome preserves p(d): the surcharge is
    p(d)=Σ_(i<j) (1−b_i)b_j [2^(j−i−1)+[j=i+1]],
and complement plus reversal preserves every term. Complement moves the last bit between0 and1. Thus every such pair yields two genuine Hamilton-path counts differing by2 at the **same** high address and same Y.

The number of distinct pairs is explicit. Let g(w)=p(w)+w+(w mod2) for a fixed-length palindrome w. For outer bits both0, d=2w, p(d)=g(w). For outer bits both1, the complement provides the same p. The function g on sorted length-l palindromes is strictly increasing for even l, and weakly increasing with precisely one tie (the largest two) for odd l≥3. At l=1 it is strict.

Proof by recursion: write outer bits 0 or1 and inner palindrome v length l−2, with b=v mod2. The corresponding g values are
    g_0=g(v)+2v,
    g_1=g(v)−2b+3·2^(l−2)+2.
The zero block is strict. Boundary between blocks has gap4 for l≥2 by substituting the all-ones inner value and the zero inner value. In the one block the inner parity b changes only once, at its own outer-bit boundary; its gap4 is reduced to2, so no new tie. All internal ties survive only in this outer-one block. Direct l=1,2,3 values establish the claimed bases (at l=3 the last two tie at8). Induction proves the result.

Consequently for k=2r≥2 there are exactly 2^(r−1) distinct consecutive pairs in the zero-skew fiber. For k=2r+1≥5 there are exactly 2^r−1 pairs; at k=3 there are two. They are all disjoint because p is even and the pair baselines differ by multiples of6. The entire paired cluster lies in a window of width 3·2^(k−2)+2 above F(2^k u,Y) for k≥3, with equality at the maximum; k2 has width2. Example k=8 gives eight disjoint consecutive pairs at every positive Y, not only at a sampled radius.

This is a constructive, exact use of the odd/even reflection split. It does not yet prove these clusters cover consecutive target intervals at growing heights; the nonzero skew fibers and their carries are the next useful test. The first moments of their marks do not replace p(d).

## Replay
```js
function p(n){let s=0;while(n>1){let u=n>>1;if(!(n&1))s+=u+(u&1);n=u}return s}
for(let k=2;k<=20;k++){
 let r=Math.ceil(k/2),V=new Set;
 for(let a=0;a<2**r;a++){
  let d=0;for(let i=0;i<k;i++)if(a>>Math.min(i,k-1-i)&1)d|=1<<i;
  V.add(3*p(d)+2*(d&1));
 }
 let want=k%2===0?2**(k/2):k===3?4:2**((k+1)/2)-2;
 if(V.size!==want||Math.max(...V)!==(k===2?2:3*2**(k-2)+2))throw Error(k);
}
```
The k=2 width exception is already included in the replay.

Archive bridges: [ordinary-Aut compiler](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-ordinary-aut-characteristic-compiler-atlas.md) (retain canonical quotient and separately transport the residual mark), [fixed-sum Zeckendorf partner graph](https://github.com/eliottcassidy2000/math/blob/f4274594106a7bd766eb93ea14a3286310af884a/07-reflections/summand-graph-fermat-zeckendorf.md) (the equal-bit positions of the ternary quotient are the independent choices), and [antipodal loneliness](https://github.com/eliottcassidy2000/math/blob/f4274594106a7bd766eb93ea14a3286310af884a/07-reflections/loneliness-is-antipodally-paired.md) (an involution-paired hole is one orbit but an asymmetric marker can read the difference). The new proof is exact in the documented explicit tournament carrier.
