# Change of root and reconstruction from the marked DRT critical pairing

Use the [split two-boundary construction](https://github.com/eliottcassidy2000/each-problem/commit/734b076e161bfcee8e675d29e4ce08e16d65ddd9). Put m=(n+1)/4, h≡1 mod n and h≡0 mod m. Write S_ij=+1 for i→j, S_ii=0. Let p_i be the zero-sum projection of e_i, s_i=[h p_i] in D(L)=Λ*/LΛ, and b=[hL p_i]. Use superscript * for the analogous elements in D(Lᵀ). Pair D(Lᵀ) × D(L) by
⟨x,y⟩=<x,L⁻¹ y> mod Z.
As in the source, the two lines are b and s_i and the marked complement is the annihilator of b*,s_i*. Let ι_i be its canonical lift of K(L)=Λ/LΛ*.

## Exact root transition

The first generator b is **independent of the root**, not only of its order: its representative difference is hL(e_j−e_i)∈LΛ. Let κ_ij be the n-primary part of the named critical class e_j−e_i. The second generator changes by
```
s_j = s_i + ι_i(κ_ij) − 2 S_ij b.
```
Indeed the difference lies in Λ/LΛ and its critical image is κ_ij. To recover the coefficient of b, pair against s_i*. Since ⟨s_i*,b⟩=−1/n, that coefficient is minus n times ⟨s_i*,s_j−s_i⟩. From L⁻¹=Lᵀ/(nm) on the zero-sum space, this is −(h²/m)(L_ji−L_ii) modulo n, i.e. 4(d+A_ji)=−2S_ij mod n.

For an arbitrary critical class k, the complement itself changes by
```
ι_j(k) = ι_i(k) + n⟨κ_ij*, k⟩_K b.
```
Here the pairing is the induced critical pairing against the converse critical group. The expression n times its n-primary value is read in Z/n. The lift ι_i already annihilates b* and s_i*. Moving the latter to s_j* adds the pairing against the named difference κ_ij*, and the displayed correction cancels it using ⟨s_j*,b⟩=−1/n. Both equations are independent of representative choices; they record the signed shear beyond the abstract direct-sum statement.

## The marked critical pairing reconstructs the tournament

On the primes dividing n, K(L) and K(Lᵀ) are canonically the **same** quotient with the same named differences. Indeed L+Lᵀ=nI on the zero-sum space, and nΛ* is contained in both images LΛ* and LᵀΛ* locally at those primes, since nL⁻¹=Lᵀ/m and m is a unit there. The critical pairing is perfect: vanishing against all x∈Λ forces L⁻¹y∈Λ*. It is alternating on the common n-primary group: L⁻¹+L⁻ᵀ=I/m, whose pairing on representatives in hΛ is integral, and n is odd.

For a fixed root r, the **marked** classes κ_ri and their pairings give exactly the signed triangle circulation:
```
n⟨κ_ri,κ_rj⟩_K = 2(S_ri+S_ij+S_jr) mod n.
```
For distinct sites this follows by expanding (h²/m)(e_i−e_r)ᵀ Lᵀ(e_j−e_r), using h²/m≡4 mod n. For repeated sites both sides are zero. If n≥7 the four residues ±2,±6 are distinct, so lift the pairing to the unique signed value T_ij=S_ri+S_ij+S_jr in {−3,−1,1,3}, with degenerate entries zero. Then by regularity
```
a_i = (1/n) Σ_j T_ij = S_ri,
S_ij = T_ij − a_i + a_j.
```
Thus one rooted named paired critical group reconstructs every arc. This does not say that the unmarked abstract critical group alone determines the tournament. Changing root rearranges the complement by the explicit shear above, rather than losing a vertex mark.

## Replay

The code uses the exact pairing residues from Lᵀ and reconstructs the skew sign matrix. On the [722 McKay order-27 representatives](https://users.cecs.anu.edu.au/~bdm/data/drtourn27.txt), it checks 526,338 ordered entries, including degenerate ones.

```js
const replay=(lines)=>{
let checks=0;
for(const s of lines){
const n=27,d=(n-1)/2,A=Array.from({length:n},()=>Array(n).fill(0));
let p=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){A[i][j]=+s[p++];A[j][i]=1-A[i][j]}
const S=A.map((r,i)=>r.map((v,j)=>i===j?0:2*v-1)),L=A.map((r,i)=>r.map((v,j)=>i===j?d:-v));
const rem=x=>(x%n+n)%n, r=0;
const T=A.map((row,i)=>row.map((_,j)=>{const q=rem(4*(L[j][i]-L[r][i]-L[j][r]+L[r][r]));if(i===r||j===r||i===j){if(q)throw Error("degenerate");return 0}const ans=[-3,-1,1,3].find(z=>rem(2*z)===q);if(ans===undefined)throw Error("decode");return ans}));
const a=T.map(row=>row.reduce((s,v)=>s+v,0)/n);
for(let i=0;i<n;i++)for(let j=0;j<n;j++){if(T[i][j]-a[i]+a[j]!==S[i][j])throw Error("bad reconstruction");checks++}
}
return checks};
```
