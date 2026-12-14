# Exact negation-preserving packing on two independent index-two clocks

The [sign-quotient reduction](https://github.com/eliottcassidy2000/abstract-structures/blob/69dd70b105a29dce21b6e6eabfefd511690d9d99/matrix-tournament/schur-sign-quotient-equivariant-product.md) says that packing invariant under negation is twice the maximum matching of three distinct opposite-orbit pairs. The [unrestricted two-prime construction](https://github.com/eliottcassidy2000/math/commit/9bacd162a2ee58f34923a90031eb954596621afe/research/schur-two-index-two-prime-towers-exact.md) does not require that symmetry. Here is its exact cost in the stable independent case.

**Theorem.** Suppose p,q have odd doubling order of index two, the order grows immediately at both primes, and the orders on p^a and q^b are coprime. If a,b≥1, the maximum number of orbit triples in a negation-invariant matching on g=p^a q^b is
```
2 floor((a+b+2ab)/3).
```
This applies, for instance, to 7^a 23^b for all positive a,b. It is the unrestricted upper bound floor((2a+2b+4ab)/3), except for a loss of one triple when a+b+2ab≡2 mod 3. In contrast, at a *pure power* p^a of the same type, no nonempty negation-invariant matching exists, even though unconstrained packing gains floor(2a/3) triples. Passing to a second coordinate removes this unbounded symmetry cost.

## Signed grid and local move

Index the two CRT coordinates by their additive-order heights (i,j): 0 means zero and positive i means order p^i (similarly q^j). Immediate order growth makes the local unit orbit just the choice of sign of a fixed subgroup orbit. Coprime local orders mean the global orbits are literal tuples of these local orbits, since the independent doubling powers can be synchronized by CRT on their exponents. After negation, each nonzero axis point has one class; each interior point has two classes, the relative signs. Thus the sign quotient has a+b+2ab vertices, giving the upper bound.

At any interior point (i,j), consume its **two** relative signs to send one Schur target to a point of the same row or column with strictly smaller other height, including zero. This can hit a prescribed sign class of the target. In the coordinate of reduced height, take A of the upper height and the second input C−A where C is the desired target. Its scaled unit is −A modulo that prime, so the two inputs have opposite local orbits. In the unchanged coordinate take both inputs equal to half the target; they are in the same local orbit. Therefore the two inputs are distinct relative sign classes and add to exactly the target. This is the finite register distinction in the [residue-tree precision atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/residue-tree-precision/README.md): it matters which coordinate actually dropped.

## Tile a strip, then close the corner

Increase a by three. In one row (say j=1), send each of the three new interior pairs to its own new p-axis point (i,0). In any other old row, use the two upper-height pairs as donors and hit the two relative signs of the lowest of the three new points. This tiles every new vertex, including the three new axis points. The transposed move increases b by three. So it is enough to handle a,b∈{1,2,3} without ever removing the nonempty second axis.

If one dimension is 1, every interior pair can feed the varying axis at its own height, leaving just the other axis point. At (2,2) send the four donors to the four different axis points; at (2,3) use five donors for the five different axis points, leaving one interior pair. The transposed corner works identically. At (3,3), let (2,1) and (1,2) feed the two signs at (1,1). The remaining six donor points (1,3),(2,2),(2,3),(3,1),(3,2),(3,3) feed p₁,p₂,q₃,q₁,q₂,p₃ respectively. This covers all 24 classes. The replay gives the exact axis assignments also at (2,2), (2,3) and validates every pair of depths through 40.

On a pure prime-power axis every height is just one sign quotient class. In any Schur relation the largest additive order must occur at least twice, by the valuation property. So three different sign quotient classes cannot occur in a single relation. This explains why the two-coordinate construction does not follow from a symmetry-preserving tensor of pure packings.

```js
function bank(a,b){
 const A=(a-1)%3+1,B=(b-1)%3+1,T=[];
 const donor=(i,j,u,v,s=0)=>T.push([i,j,u,v,s]);
 if(A===1){for(let j=1;j<=B;j++)donor(1,j,0,j);}
 else if(B===1){for(let i=1;i<=A;i++)donor(i,1,i,0);}
 else if(A===2&&B===2){
  donor(1,1,1,0);donor(1,2,0,2);donor(2,1,0,1);donor(2,2,2,0);
 }else if(A===2&&B===3){
  donor(1,1,1,0);donor(2,1,0,1);donor(1,2,0,2);donor(2,2,2,0);donor(1,3,0,3);
 }else if(A===3&&B===2){
  donor(1,1,0,1);donor(1,2,1,0);donor(2,1,2,0);donor(2,2,0,2);donor(3,1,3,0);
 }else{
  donor(2,1,1,1,0);donor(1,2,1,1,1);
  donor(1,3,1,0);donor(3,1,0,1);donor(2,2,2,0);
  donor(2,3,0,3);donor(3,2,0,2);donor(3,3,3,0);
 }
 for(let k=A+1;k<=a;k+=3){
  for(let i=k;i<k+3;i++)donor(i,1,i,0);
  for(let j=2;j<=B;j++){donor(k+1,j,k,j,0);donor(k+2,j,k,j,1);}
 }
 for(let k=B+1;k<=b;k+=3){
  for(let j=k;j<k+3;j++)donor(1,j,0,j);
  for(let i=2;i<=a;i++){donor(i,k+1,i,k,0);donor(i,k+2,i,k,1);}
 }
 return T;
}
for(let a=1;a<=40;a++)for(let b=1;b<=40;b++){
 let seen=new Set,T=bank(a,b);const mark=(i,j,s)=>{
  const t=[i,j,s].join(",");
  if(i<0||j<0||i>a||j>b||(!i&&!j)||((!i||!j)&&s)||seen.has(t))throw Error("label "+t);
  seen.add(t);
 };
 for(const [i,j,u,v,s] of T){
  if(!(i===u&&v<j||j===v&&u<i))throw Error("bad relation");
  mark(i,j,0);mark(i,j,1);mark(u,v,s);
 }
 if(T.length!==Math.floor((a+b+2*a*b)/3))throw Error("count "+[a,b,T.length]);
}

```
