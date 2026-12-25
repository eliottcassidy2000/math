# A five-site hidden beta register tunes arbitrary 3-adic depth with one physical swap
2026-12-25. Extends the [strong endpoint wrap and 2–3 beta ladder](https://github.com/eliottcassidy2000/each-problem/commit/1832a529667fe146af1211fc1e79b5fdeb5a0120) and the older [March beta basis](https://github.com/eliottcassidy2000/math/commit/a1726ae866e7a4cd0ab333cd6e79ba5476029d64). The key register is occupied support size, which is not present even in the complete ordinary odd-pack polynomial.

## General named-block formula
Write P_B(x)=Σ_C x^|C| over unordered physically disjoint odd-cycle packs C, and R_B(x,z)=Σ_{S⊆V} H(B[S])P_(B−S)(x) z^|S|, with H(empty)=1. By the odd-cycle identity, expand H(B[S]) into packs and combine them with those on the complement. A named global pack with k cycles of odd lengths ℓ_i and u unused vertices contributes
    (1+z)^u ∏_(i=1)^k (x+2z^ℓ_i).
Each cycle goes wholly on one shore and each unused site independently chooses a shore. Therefore R_B(x,1)=Σ_C 2^u(x+2)^k and R_B(x,−1)=Σ_full C (x−2)^k. In particular at x=2 the latter is zero for **every nonempty block**, even at even order. This sharpens the naive parity argument, which only gives the vanishing for odd orders.

Take an ordinal sum of nonempty blocks B_i and append endpoints a→base→b→a. Any cycle not internal to one block passes through both endpoints and one odd-size path through the base. Its path segments are independent in prescribed block order. Thus
    P_wrap(x)=∏ P_Bi(x) + (x/2)[∏ R_Bi(x,1)−∏ R_Bi(x,−1)].
At x=2 this becomes H_wrap=∏ H(B_i)+∏ Z(B_i), where Z(B)=Σ_S H(B[S])H(B−S). All such wrapped boards are strong.

## Two indistinguishable five-site blocks
For labelled n=5 use mask bits i<j in lexicographic order, bit1 means i→j and bit0 means j→i. Masks 40 and 76 give respectively B and C. Since n=5 no 2-pack is possible, and in each board P=1+7x, H=15. Yet cycle counts (c3,c5) are (4,3) and (5,2). The retained R registers are
    R_B(x,1)=70+19x,   R_C(x,1)=76+22x,
    R_B(x,−1)=3(x−2), R_C(x,−1)=2(x−2).
In particular Z_B=108 and Z_C=120. Thus they agree in the complete ordinary beta basis P(y−1)=7y−6, not simply the H evaluation, but disagree in the support-refined register. No smaller-order collision of (P,Z) is possible: for n≤4 every nonempty odd cycle is a triangle and there is at most one per pack, so P determines its unused count and Z. This is a marked-composition failure at the same 4→5 threshold that recurs in the tournament cube construction, not a claim of a common geometric object.

## Arbitrarily large valuation change with one block substitution
Take r≥1 copies of C and t singleton blocks, with t≥1. Wrap as above and call the strong board T. Replace exactly one C by B, leaving all other sites and cross-block arcs unchanged, to obtain T'. Both have n=5r+t+2, and their unwrapped bases have the same complete ordinary odd-pack polynomial (1+7x)^r. But
    H(T) = 15^r + 120^r 2^t = 15^r (1+2^(3r+t)),
    H(T')= 15^r+108·120^(r−1)2^t.
Consequently v3(H(T'))=r and when 3r+t is odd,
    v3(H(T))=r+1+v3(3r+t).
For every desired d≥1 choose t positive with 3r+t an odd integer of exact valuation d−1 (e.g. 3^(d−1) times an arbitrarily large odd number coprime to3). One physical five-site block substitution therefore changes the exact 3-adic depth by d, while keeping order, all other arcs, and the unwrapped ordinary beta register. This proves unbounded independent tuning, not arbitrary prime or odd H coverage, and no claim of bounded arc edits smaller than that block.

For t≥1 the full wrapped difference P_T−P_T' equals
    (x/2) · 2^t (76+22x)^(r−1) · 3(x+2).
This polynomial is coefficientwise positive in its nonzero degrees: the same substitution changes the sign of no Hamilton coefficients, while changing the depth of their evaluation via cancellation mod 3. Again the ordinary beta axis alone before wrapping cannot decide composition.

## Direct replay on the two blocks
```js
function local(M){let n=5,A=Array(n).fill(0),k=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++,k++)if(M>>k&1)A[i]|=1<<j;else A[j]|=1<<i;let N=1<<n,dp=Array.from({length:N},()=>Array(n).fill(0)),H=Array(N).fill(0),cy={3:0,5:0};H[0]=1;for(let i=0;i<n;i++)dp[1<<i][i]=1;for(let U=1;U<N;U++)for(let i=0;i<n;i++)if(U>>i&1){let d=dp[U][i];H[U]+=d;for(let j=0;j<n;j++)if(!(U>>j&1)&&(A[i]>>j&1))dp[U|1<<j][j]+=d}
let Z=0;for(let U=0;U<N;U++)Z+=H[U]*H[(N-1)^U];
for(let root=0;root<n;root++){function walk(i,U,l){if((l===3||l===5)&&(A[i]>>root&1))cy[l]++;for(let j=root+1;j<n;j++)if(!(U>>j&1)&&(A[i]>>j&1))walk(j,U|1<<j,l+1)}walk(root,1<<root,1)}
return [H[N-1],Z,cy[3],cy[5]]}
console.log(local(40),local(76)); // [15,108,4,3], [15,120,5,2]
```

The typed connection to the [old complement support](https://github.com/eliottcassidy2000/math/commit/87533b9f8edbe2255f31a001ef9856b1eb6af4b0) and [named 5–5 contact probability](https://github.com/eliottcassidy2000/math/commit/df55afd69efed0531e4769e41da1a705d65ecdda) is exact: the length-marked support is required to transport cycle packs through a physical attachment. The [private-prime bounded-gap construction](https://github.com/eliottcassidy2000/each-problem/commit/55846732dcaf40a16dacf3d3a7bd902ec1d76c42) uses factorization of ordinal-ish blocks; here a single strong closure and a local fixed-P collision instead tune independent valuation by changing one weighted stock. The [small first-coefficient classification](https://github.com/eliottcassidy2000/each-problem/commit/b9af545afffd620da76b0845fe22056aa1631d73) suggests including support-refined stock, not only alpha, in any extension alphabet. No unrestricted Chan–Pak or prime coverage claimed.
