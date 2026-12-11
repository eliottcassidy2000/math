# A third scalar removes the odd midpoint obstruction with high probability

[Ramanujan's midpoint obstruction](https://github.com/eliottcassidy2000/math/commit/fc804fdd16a017f842727eae4684ec56efef063d) is sharp for symmetric **two-scalar** observers on an odd transitive parent: certain binary attachments collide on half an arbitrary observer bank. Here the next even coefficient of the normalized spectral average suppresses every pair in that midpoint family to collision probability O(n^(-1/2)) under independent fair symmetric observer signs. If the two contrasted orbits lie in the inside half, no symmetric observer collides at all on the three scalars. In particular, for any fixed θ<1/2, a constant-size bank separates all pairs in this witness family against θ of the replies corrupted as n→∞. This is not a worst-case bound for all attachment pairs or an improvement to the global three-scalar theorem.

## The spectral difference on the old collision set

Use n=2m+1, paired orbit indices 0,…,m−1 from outside to inside, with middle vertex m. For endpoints k<l of the same parity let r=(k+l)/2. In full vertex coordinates, let a put +1 at the center and −1 on both vertices of pair r. Let b put +1 on pair k and −1 on pair l. The two attachments have symmetric parts a±b and arbitrary common antisymmetric filler at unused pairs. The old two scalars agree iff w_k=w_l: the constant quadratic cross term is zero by the midpoint identity and wᵀa=w_m−2w_r is never zero.

On this old collision set the difference of the next even coefficient is, by [the spectral Schur expansion](https://github.com/eliottcassidy2000/math/commit/2c564fdaffac8a0dd513597f39c9d82f36283330),
```
Δ(vᵀA⁴v) − 2Δ[(wᵀv)(wᵀA²v)]
  = 4[⟨S,T⟩ − (wᵀa)(wᵀT)],     S=A²a, T=A²b.
```
The wᵀb term is zero, and the antisymmetric filler contributes to neither projected factor, since both w and A²w are symmetric. The norm cross term with the filler likewise cancels. Thus this is an exact formula independent of the filler.

One can compute its two vectors without a matrix power:
```
(A²)_(ij)=2|i−j|−n+1_(i=j)
S_i=1+2r−2|i−r|+1_(i=m)−1_(i=r)
T_i=2(|i−k|−|i−l|+l−k)+1_(i=k)−1_(i=l)      (0≤i≤m)
```
The other half is obtained by reflection. In particular T is zero for i<k and strictly positive for k≤i≤m. If k≥floor(m/2) and the pair exists, S_i≥4 on that support: before the midpoint S_i=1+2i, at r it is 2r, and beyond r its minimum is at the center, where the extra diagonal term is retained. Thus ⟨S,T⟩≥4‖T‖₁ whereas |(wᵀa)(wᵀT)|≤3‖T‖₁. This gives deterministic separation for all such inner contrasts.

## Outside contrasts: a long remaining sign sum

For k<floor(m/2), condition on the four signs w_k,w_l,w_r,w_m. Either the old readout already differs, or the new tie requires wᵀT to equal one exact real value, because wᵀa is odd and nonzero. On the remaining at least m−k−3 paired orbits in the support, the independent signs carry nonzero coefficients 2T_i. A fixed value of a sign sum with s nonzero coefficients has probability at most binom(s,floor(s/2))/2^s: switch negative coefficients, then equal-value subsets form an antichain. The conditional probability is therefore O(m^(-1/2)) uniformly in k,l. A constant number of small cases is absorbed in the absolute constant.

There are O(m²) possible endpoint pairs, and the difference test does not depend on the common filler. For M independent observers and fixed θ<1/2, the probability that one pair still collides on at least (1−2θ)M rows is bounded by 2^M[C m^(-1/2)]^ceil((1−2θ)M). Choose M depending only on θ to beat the polynomial union bound. Rows can be required distinct as their ambient sign space is exponential. This proves the restricted near-half correction result, with no claim that a third scalar separates all attachments with that budget.

An exact hostile example remains: m=4,k=0,l=2, observer orbit/center signs (+,+,+,−,−). Here w_k=w_l and the third coefficient also ties. Thus the new coefficient does not remove every individual outside collision.

## Exact finite replay

```javascript
const dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0);
let tests=0,late=0,example=null;
for(let m=3;m<=11;m++){
 const n=2*m+1, A=v=>v.map((_,i)=>v.reduce((s,x,j)=>s+Math.sign(j-i)*x,0));
 for(let k=0;k<m;k++)for(let l=k+2;l<m;l+=2){
  const r=(k+l)/2,a=Array(n).fill(0),b=a.slice();
  a[m]=1;a[r]=a[n-1-r]=-1;b[k]=b[n-1-k]=1;b[l]=b[n-1-l]=-1;
  const S=A(A(a)),T=A(A(b)),C=dot(S,T);
  for(let i=0;i<=m;i++){
   const s=1+2*r-2*Math.abs(i-r)+Number(i===m)-Number(i===r);
   const t=2*(Math.abs(i-k)-Math.abs(i-l)+l-k)+Number(i===k)-Number(i===l);
   if(S[i]!==s||T[i]!==t)throw Error("profile");
  }
  if(T.some(t=>t<0)||dot(a,T))throw Error("midpoint");
  for(let mask=0;mask<1<<(m+1);mask++){
   const w=Array.from({length:n},(_,i)=>mask>>Math.min(i,n-1-i)&1?1:-1);
   if(w[k]!==w[l])continue;
   const hit=C===dot(w,a)*dot(w,T);
   if(k>=Math.floor(m/2)){
    if(hit)throw Error("late collision");
    late++;
   }
   if(m===4&&k===0&&l===2&&hit)example??=mask;
   tests++;
  }
 }
}
if(example!==7)throw Error("missing early collision");
console.log({tests,late,example});
```
Checks: 84,648 old-collision cases, 19,296 in the inner region, and the stated outside witness.

* [The even third-scalar bound](https://github.com/eliottcassidy2000/math/commit/be5315df7c2857249743d8a967c8788de0a304f1) uses a related expansion but a different witness: its two separated contrasts can both have zero observer sum. Our center factor never vanishes.
* [The random-parent critical observer gap](https://github.com/eliottcassidy2000/math/commit/8ecc3c0b112cd5d9f19b39e28103b9303908e22d) keeps sparse and dense obstructions separate. Here the attachment difference itself is sparse, but its second skew iterate spreads across half the paired orbits, supplying the needed concentration bound.
* [The exact Hamilton direction budget](https://github.com/eliottcassidy2000/math/commit/9990f1e02e987b3fde8a47590b89fe03cf2f084e) keeps the number of directions distinct from the number of visited points. Here an observer uses one additional coefficient but sees a long vector of weighted orbit signs.
