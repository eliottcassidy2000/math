# The maximal-order gate for stationary Frobenius overlaps

The [rank-two stationary Frobenius calculation](https://github.com/eliottcassidy2000/math/blob/eff1b9a1d22bb9ed770fdac80e297d96c588a613/research/absolute-shtuka-marked-triangle-cech-defect-frobenius-price.md) is exact for a linear rank-two operator of determinant valuation one. Here is a higher-rank criterion and a uniform bound for the same defect. This is a linear local test, not a definition of an absolute shtuka. It keeps the actual lattice maps, as in the [Pasch control](https://github.com/eliottcassidy2000/math/blob/493124e0d811fb1f3f6689883c3fd55ea8849029/research/ramanujan-pasch-trade-same-tournament-shadow-different-integral-gluing.md), not merely the shape of the nerve.

Let T be semisimple on a finite-dimensional Q_p-vector space V and preserve a full Z_p-lattice. Then K=Q_p[T] is a product of fields and O=Z_p[T] is an order. For three T-stable lattices put
     
    D(A;B,C) = (A∩(B+C))/((A∩B)+(A∩C)).
     
**Exact stationary vanishing criterion.** Every triple has D=0 iff V has multiplicity one over each field factor of K and O is the maximal order.

If these conditions hold, the coordinate idempotents lie in O and each coordinate lattice is a fractional ideal of its local DVR. The operations take place in a product of chains. If a field factor has multiplicity at least two, take a maximal-order lattice in that factor and reduce its two free coordinates by the field uniformizer; three distinct lines in the resulting plane lift to stable lattices with nonzero D. Other coordinates are held fixed. In particular this obstruction exists even when O itself is maximal.

For the remaining converse identify V with K, with multiplicity one. A finite algebra over Z_p splits as a product of local rings ([Stacks, Tag 04GH](https://stacks.math.columbia.edu/tag/04GH)); take a nonmaximal local factor with maximal ideal m, residue field k, and maximal order Omax in its fraction algebra. The k-space Omax/m Omax has dimension at least two. Indeed it is nonzero by Nakayama; the element 1 is nonzero because m Omax is an ideal and cannot be the whole ring. If it spanned, then Omax=O+m Omax, so Nakayama on Omax/O would make Omax=O. Choose three distinct lines in a common plane of that k-space and take their full preimages in Omax (and the same lattices at the other factors). They are O-stable, since O acts via k in the quotient. All pair intersections are the common kernel, while the sum of any two includes the preimage of the third. Thus D has a nonzero residue-field line.

**Uniform depth bound for multiplicity one.** If c is the smallest nonnegative integer with p^c Omax⊂O, then p^c kills D for every stationary triple. Let A⁺=Omax A and similarly for B,C. These saturated-order lattices split into fractional-ideal coordinates. For x∈A∩(B+C), distribute each field coordinate of x to whichever of B⁺,C⁺ is larger there. This writes x=b+c′ with b∈A⁺∩B⁺ and c′∈A⁺∩C⁺. Multiplication by p^c puts them in A∩B and A∩C, because the conductor containment works for all three original lattices. Thus the bound depends on the order, not just the determinant valuation or pair ranks.

## Sharp stationary example with determinant valuation one

For any h≥1 take T=diag(1,1+p^h,p) on Q_p³. Its determinant has valuation one and its eigenvalues are all distinct. The third factor splits off integrally because its eigenvalue is a unit distance from both others. The order on the first two coordinates is exactly {(x,y)∈Z_p² : x≡y mod p^h}: polynomial evaluation gives the congruence, and constants plus the polynomial X−1 give the reverse inclusion. Thus c=h.

On the first two coordinates use
     
    A=Z_p(e₁+e₂)+p^h Z_p²,
    B=Z_p e₁+p^h Z_p²,
    C=Z_p e₂+p^h Z_p²;
     
add the same Z_p e₃ to all three. Each is T-stable because the first two eigenvalues agree modulo p^h. Their common pair intersections in the plane are all p^h Z_p² and all pair sums fill the plane. Therefore D=Z_p/p^h, attaining the conductor bound. Keeping the operator, not just its determinant or slope multiplicities, is necessary. In the repeated case diag(1,1,p), the same fixed operator allows all h; its order is already maximal in its smaller fraction algebra, but the unit field factor has multiplicity two.

The [local reduction predicate](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/blob/b6040c98eccabf26088d5d03974e504d9521325a/Edition/P/ZeroEstimates/F/FieldReductionBasics.lean) concerns an actual marked dimension test after coefficient Frobenius. It is not the same as stability under the linear T here. A useful next question is whether the conductor bound survives in a semilinear realization after taking a compatible linear return, and what ramified precision it consumes. Neither an across-prime comparison nor Alpöge's unpublished definition is supplied.

## Direct check of the finite shadow

Reduce the first two coordinates modulo p^h. Axes and diagonal are invariant under T, intersect in just zero, and the axes sum to the full module. The diagonal is therefore exactly the defect in this quotient.

```js
let checks=0;
for(const p of [2,3,5,7])for(let h=1;h<=4;h++){
 const q=p**h;
 const line=(a,b)=>new Set(Array.from({length:q},(_,j)=>(a*j%q)*q+b*j%q));
 const R=[line(1,0),line(0,1),line(1,1)];
 for(let i=0;i<3;i++)for(const x of R[i]){
  if(!R[i].has((Math.floor(x/q)%q)*q+(((1+q)*(x%q))%q)))throw Error("stability");
  for(let j=i+1;j<3;j++)if(x&&R[j].has(x))throw Error("intersection");
  checks++;
 }
 if(R[2].size!==q||!R[2].has(q+1))throw Error("order");
}
if(checks!==11190) throw Error(checks);
```
