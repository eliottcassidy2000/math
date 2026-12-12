# The signed-square global agreement gap is at least linear in the unit count

2026-12-12. **Proved:** write G=(R/2^k I)^× for the visible units of the dyadic signed-square order, at k≥3. A single set-theoretic section into (R/2^k R)^× can multiply correctly on at most
```
       (5/8)|G|² − (3/16)|G|
```
ordered pairs. This improves the [one-pair strict gap from the identity cell](https://app.slack.com/archives/C0CR5PHT4LR/p1797049981471659). It uses the [normal-packet proof of the five-eighths ceiling](ramanujan_signed_square_multiplicative_section_five_eighths_20261212.md) and applies the same-representative constraint across an entire index-two subgroup. Combining this diagonal calculation with the [independent full identity-strip bound](https://github.com/eliottcassidy2000/math/commit/32a20fc17cf3e59bdca1c08ed32a8eaafb3470dd) gives the stronger deficit 35m−20, where m=|G|/16, as detailed below. No global optimum, lower bound on the optimum, or depth-independent gap is claimed.

## Where identical marginal gauges matter

Keep the earlier matrix conventions I=[[a,2b],[c,d]], R determined by a=d,b=c mod 2. Write H=1+2^(k−1)I modulo 2^k I and K=I/R. Inside H take the two-dimensional W with generators from X₁=diag(1,0) and X₂=[[0,2],[0,0]]. Its commuting lifts have binary square carries (1,0),(0,1). Let G₀ be the index-two subgroup of G with b,c even. Then G₀ centralizes H visibly: for M∈G₀, [M,I]⊂2I since M≡1 modulo 2I. In particular the universal 4×4 cell partition from the full normal H includes every diagonal cell xW×xW with x∈G₀. To see this, on xH×xH the conjugation used to align left and right W-moves is trivial, so both coordinates are partitioned into exactly the W-cosets. On the rest of G×G the original conjugated partition still works.

Take a lift M of x∈G₀ and put N=(M−1)/2∈I, ν=δ(N)∈K. This ν depends only on the visible mod-4 residue of x and is unchanged on xW because k≥3. Write u,v∈F₂² for the two shifts and L(u) for the earlier bit-ordered lift. The lift-level commutator in moving L(u) past M is
```
 λν(u) = (0,ν₁u₂+ν₂u₁).
```
Indeed [M,1+2^(k−1)X_u] is 2^k times [N,X_u] as an additive commutator. The divided diagonal difference of [N,X_u] is zero mod 2, and its divided off-diagonal difference is the displayed alternating determinant. Passing from the additive difference to the multiplicative central correction does not change δ, as M and L(u) are 1 modulo 2I.

Because both marginals now represent the *same* four visible units, the defect on xW×xW has the form
```
 (u₁v₁,u₂v₂) + λν(u) + f(u)+f(v)+g(u+v).
```
The output gauge g can be relaxed to an arbitrary function, even when the output coset coincides with the input coset. The constant of f cancels, so assume f(0)=0. The exact local maxima in this relaxed problem are
```
 ν              (0,0)   (1,0)   (0,1)   (1,1)
 successes        9       9       7       9     out of 16.
```
For a fixed f, each g(w) serves only the four pairs with u+v=w. Its optimum is the mode of the four values of the other terms. The complete calculation therefore needs only the 4³ assignments of f at nonzero u for each ν; the replay below evaluates that formula and verifies the commutator directly. In particular the strict gap is not confined to cases where M commutes intrinsically with both lifts; one nontrivial commutator type costs three agreements instead of one.

## Count the losses

All four ν occur equally often on G₀: mod 4, the two odd diagonals and two even off-diagonal coordinates can be chosen independently. The mod-4 distribution is uniform at each k≥3. Thus each ν gives (|G|/2)/4/4=|G|/32 W-cosets, each with one diagonal cell of 16 pairs. The universal bound on a cell is 10. Subtracting the guaranteed losses 1,1,3,1 across the four types gives 6·|G|/32=3|G|/16 missed pairs beyond the universal ceiling. Here |G|=2^(4k−3), so at k=3 it removes 96 pairs rather than just one. The error fraction below the universal ceiling still tends to zero with k.

## Add the independent identity strips

The full identity-strip bound loses 32m−16 pairs below the universal ceiling on (H×G)∪(G×H) alone. Our diagonal-cell losses intersect that region only inside H×H: its four W-cosets have ν=(0,0), so our accounting there charges exactly four pairs. Outside the identity strips we therefore add 3m−4 guaranteed lost pairs. The sum is 35m−20, so the combined success fraction is at most 5/8−(35m−20)/(256m²), with no double counting. At depth three this excludes 1,100 additional pairs below the universal ceiling.

```js
const id=[1,0,0,1],parity=x=>(x%2+2)%2;
const mul=([a,b,c,d],[e,f,g,h])=>[a*e+2*b*g,a*f+b*h,c*e+d*g,2*c*f+d*h];
let commutators=0,cells=0;
for(let k=3;k<=6;k++){
 const q=2**k;
 for(const a of [1,3])for(const d of [1,3])for(const b of [0,2])for(const c of [0,2]){
  const X=[a,b,c,d],nu0=parity((a-d)/2),nu1=parity((b-c)/2);
  for(let u=0;u<4;u++){
   const L=id.map((x,i)=>x+(i<2?(q/2)*(u>>i&1):0)),Z=mul(L,X),W=mul(X,L);
   const D=Z.map((z,j)=>z-W[j]);
   if(D.some(t=>t%q))throw Error("not visible central");
   if(parity((D[0]-D[3])/q)!==0||parity((D[1]-D[2])/q)!==((nu0*(u>>1))^(nu1*(u&1))))throw Error([k,X,u]);
   commutators++;
  }
 }
}
const best=[];
for(let n=0;n<4;n++){
 let mx=0;
 for(let fbits=0;fbits<64;fbits++){
  const f=[0,fbits&3,fbits>>2&3,fbits>>4],C=Array.from({length:4},()=>[0,0,0,0]);
  for(let u=0;u<4;u++)for(let v=0;v<4;v++){
   const l=2*(((n&1)*(u>>1))^((n>>1)*(u&1)));
   C[u^v][(u&v)^l^f[u]^f[v]]++;cells++;
  }
  mx=Math.max(mx,C.reduce((s,row)=>s+Math.max(...row),0));
 }
 best.push(mx);
}
if(best.join()!=="9,9,7,9")throw Error(best);
console.log({best,commutators,cells});
```
