# Neményi's two stress reads at prime-power scale: the pentagon's Dirichlet deadline

The [archived fixed isothermal net and Mac Lane comparison](../05-knowledge/results/nemenyi_mac_lane_conductor_pentagon_20261209/README.md) samples one Airy field in two ways: pressure along y=1 is affine in the step index, and the normalized deviator along the unit circle is the marked point z. Keep the same field, but allow n=p^s angular steps for any odd prime p. The pressure read still has companion A(2); the angular read has A(2cos(2π/n)). This extends the discrete marked sample of the [isothermal stress problem](https://link.springer.com/article/10.1007/s00707-008-0118-3), not Neményi's continuous theorem itself.

## The unresolved slope is now a whole prime-power register

Put d=(n−1)/2 and define the monic integer polynomial f_n by
```
z^d f_n(z+z^(-1)) = 1+z+…+z^(n−1).
```
Its d roots are the distinct polygon traces 2cos(2πj/n), j=1,…,d, and f_n(2)=n. Carry all of them in the polygon branch, not just the primitive n-th trace. Set B=Z_p[X]/((X−2)f_n), A=[[X,−1],[1,0]], J=[[1,−1],[1,−1]], and R_k=B/p^k. Then
```
A^n = I+f_n J.
```
Every entry of A^n−I vanishes on the polygon roots and is a polynomial multiple of f_n. In B the multiplier can be evaluated at 2, where A(2)^n=I+nJ, giving the identity. The full n-step return on adjacent data closes exactly when y=(u₁−u₀)(2)=0 mod p^k. The two separate branches require only p^s y=0 mod p^k: the polygon branch already closes, and the rational pressure branch sees only p^s times the slope. Since f_n is monic, its scalar multiples are faithful in R_k.

On actual adjacent states in R_k², the ratio of branchwise-close states to truly closed states is **p^min(s,k)**, and every missed residue is attained. The missing observer is y/p^max(k−s,0) mod p^min(s,k) on the branchwise-close states. Equivalently the full operator has order p^(s+k), versus p^max(s,k) on the two separate branches. For the full order, (I+f_n J)^a=I+a f_n J and the mod-p order is p^(s+1), since A^n is not identity there but A^(np) is. For the polygon branch the order is n already mod p: A^n is identity and the off-diagonal of A^(n/p) is a nonzero monic polynomial of degree n/p−1<d. The pressure order is p^k. At n=25 and k=2 this gives 25 missed closure states per true one in the ratio, not merely the single missing digit of the original five-step model.

## When the endpoint-only pentagon stops being a graph

The full adjacent-state graph-span composition still has the canonical record-preserving reassociation of [Mac Lane](https://www.mscs.dal.ca/~selinger/papers/papers/graphical-bib/public/MacLane-natural-associativity-and-commutativity-1963.pdf). Both routes of the pentagon agree over every R_k. In contrast, eliminating an m-step block from only its endpoints requires the unit coefficient C_m defined by C₀=0, C₁=1, C_(m+1)=X C_m−C_(m−1). The coefficient of u₁ in u_m is C_m. Mod p, f_n=(X−2)^d: substitute X=z+z^(-1) and use 1+…+z^(n−1)=(z−1)^(n−1). Thus R_k is local with residue X=2, and C_m is invertible iff C_m(2)=m is nonzero mod p.

For r consecutive positive input blocks with total n, write b₀=0 and b_i for the successive endpoint times. Each proper interval can occur as a node in some binary bracketing, including the original input blocks. Hence **every proper block in every bracketing can be eliminated by endpoints iff b₀,…,b_(r−1) are distinct mod p**; the final b_r returns to 0. With a fixed origin there are (p−1)(p−2)…(p−r+1) good residue patterns when r≤p, and none otherwise. For a four-input pentagon this makes 5 the first odd characteristic in which every proper reduction can be regular. For p≥5, (1,1,1,n−3) is a concrete choice; the final n-step block still has nonunit C_n and really is a boundary relation rather than a response graph.

There is a sharp ternary near miss. For p=3 and n≥9, suppose the four inputs themselves are endpoint-regular. Then b₁ and b₃ are nonzero. If b₂=0, the AB and CD blocks are both singular and spoil at least three of the five bracketings. If b₂≠0, input regularity forces b₁=b₃ (both must differ from b₂), so only BC is singular among the proper composite blocks. It occurs in two bracketings, leaving exactly **three** endpoint-regular bracketings. The lengths (1,1,2,n−4) attain three. All five still compose coherently when the full adjacent-state marks are retained. This is not a counterexample to the pentagon: it is the exact cost of forgetting the slope before performing the comparisons.
