# At the binary Taylor seam, every power of two enters the first omitted digit

This extends [Hadamard's first-denominator comparison](https://github.com/eliottcassidy2000/absolute-shtuka/blob/bec9d2bc19c26985018e88ead1901d1397a0e099/notes/marked-taylor-p-curvature-first-denominator.md) to p=2 and shift depth r=1. In that regime there is generally no power-only valuation bound tending to infinity; the convergence assumption has mathematical content.

Work in a smooth one-coordinate étale chart over the 2-adics with reduced special fiber and a finite locally free module M with connection. Write T=∇_(∂t); let Ψ be the binary p-curvature on the reduction. Over this chart ∂t^[2]=0, so T² mod 2 is the linear endomorphism Ψ. Let the lifts differ on t by 2h, and use the balanced Taylor series on a common adapted frame as in the cited theorem.

## Convergence and the missing digit

If Ψ is nilpotent, the Taylor series converges. Indeed Ψ^N=0 gives T^(2N)M⊂2M. Since T commutes with multiplication by 2, T^k sends M into 2^floor(k/(2N)) M. This extra valuation is available after applying the lift as well. With h a unit this nilpotence is also **necessary** for termwise convergence: along k=2^j the scalar Taylor coefficient has valuation exactly one, and vanishing of those terms modulo four forces a power of F*Ψ to vanish on the whole frame; Frobenius on the reduced special fiber is injective on matrix entries.

More precisely v₂(2^k/k!) equals the binary digit sum of k. Thus all terms with k≥2 that survive at valuation one are **exactly** those with k=2^j, j≥1, before any extra vanishing in h or the connection. Their odd coefficient after division by two reduces to 1. Set X=h̄² F*Ψ. The first omitted endomorphism digit is therefore

    R = X + X² + X⁴ + X⁸ + ⋯ .

For nilpotent Ψ this is a finite sum. It is the unique nilpotent endomorphism that solves R+R²=X. The displayed sum telescopes after squaring; conversely any nilpotent solution is itself reconstructed by iterating R=X+R². This does not require commutativity among all endomorphisms, only powers of the one element.

For a named subbundle L and quotient map π, the graph comparison becomes

    (S−S_<2)/2 = π ∘ R |_F*L  (mod 2),

where S_<2 is the graph of the actual linear Taylor truncation. To first order in the difference of the two Taylor matrices only the lower-left block contributes, since both top-left blocks are identity mod two and the bottom-left blocks vanish there. In particular the digit vanishes exactly when R preserves the reduced transported subbundle, equivalently when X preserves it: one direction uses the polynomial sum and the other uses X=R+R². When h is a unit this is the same preservation test as the binary curvature, but the actual digit need not equal that curvature.

## Exact examples and replay

Take the constant connection ∂t+J on a shift chain e₀→e₁→⋯→e_(n−1)→0, mark e₀, and use lifts t↦t² and t↦t²+2 in the 2-adic polynomial chart. The first omitted digit has a 1 in **every** coordinate e_(2^j) that exists, j≥1. Increasing the rank shows that no fixed finite truncation in the Taylor index reads this digit at all ranks. At rank nine the missing coordinates are e₂,e₄,e₈. The linear truncation has none of them; the curvature alone sees e₂. These are genuine local transport examples, not recovery of an absolute-shtuka gluing object, nor an identification with the unpublished Lean interface.

The replay checks 3,168 exact coefficients on constant shift chains of ranks two to thirty-three, for six shift multipliers.

```js
let checks=0;
for(let n=2;n<=33;n++)for(let h=0;h<=5;h++){
 let fact=1n,pow=1n;
 for(let k=1;k<n;k++){
  fact*=BigInt(k);pow*=BigInt(2*h);
  let d=fact,num=pow;
  while((d&1n)===0n){d>>=1n;num>>=1n;}
  let mod=Number((num%4n)*(d%4n)%4n);
  if(k>1 && mod!==(h%2 && (k&(k-1))===0?2:0))throw Error([n,h,k,mod]);
  checks++;
 }
}
console.log(checks);
```
