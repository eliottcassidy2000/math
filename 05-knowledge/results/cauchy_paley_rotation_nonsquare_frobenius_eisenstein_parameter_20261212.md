# The zero-trace Paley rotation sector has a square-discriminant parameter

Let p≡7 mod 12 be prime. In [Nemenyi's rotation correction](https://github.com/eliottcassidy2000/math/commit/bc72ea63aad2cb32611b01d570e73e38b8a4dd4f), a nonsquare-product pair of nonzero cubes u,v gives the genus-two curve y²=(x³−u)(x³−v). Its base trace vanishes, but its remaining Frobenius coefficient is not free. Its base polynomial is necessarily
```
P_p(X)=X⁴+(3k²−2p)X²+p²,
        k≡2 mod 4, k²<4p/3.
```
One may take k positive. Among such zero-trace rotation packets at a fixed prime, **at most one** can have any formal base-polynomial ambiguity after an even extension. All the others are recovered exactly from the even packet. This concerns the rotation-fixed correction, not general Paley six-cards.

## A degree-3p endomorphism on an elliptic summand

Let ρ be the order-three rotation x↦ωx. Its invariant quotient is genus zero, so 1+ρ+ρ²=0 on the Jacobian. Choose c³=uv in the base field and let τ be the involution (x,y)↦(c/x,√(uv)y/x³) over the quadratic extension. As uv is nonsquare, base Frobenius F exchanges the two elliptic summands of τ. More precisely, on the Jacobian Fτ=−τF, using that the hyperelliptic involution is −1. Also τρτ=ρ⁻¹ and Fρ=ρF.

Put S=ρ−ρ⁻¹. Then S²=−3, τS=−Sτ, and S is skew adjoint for the canonical polarization, since an automorphism of the curve preserves that polarization. Thus H=FS commutes with τ and restricts to an actual endomorphism of the elliptic abelian subvariety E=im(1+τ) over the quadratic extension. Its degree is 3p: on the Jacobian H*H=3p, and the restriction of the polarization to E gives the same adjoint relation there. On an elliptic curve the multiplier of any induced polarization under an endomorphism equals its degree. We also have H²=−3F².

Let t_H be the integer trace of H on E, and b the trace of F² on E. Taking traces in H²=−3F² gives t_H²−6p=−3b; in particular t_H is divisible by 3. Write t_H=3k. Then b=2p−3k². Since F exchanges the two summands, the base polynomial is X⁴−bX²+p². We have |t_H|≤2√(3p) by the elliptic degree/trace inequality (the degree of [n]−H is n²−n t_H+3p, and the corresponding real quadratic is nonnegative by applying the same argument to multiples of H). Equality is impossible at p≡7 mod 12. Finally all six branch points are rational, so P_p(1)=(p−1)²+3k² is divisible by 16. Because (p−1)²≡4 mod 16, this forces k²≡4 mod 16, or k≡2 mod 4.

## The unique possible sign-ambiguous packet

The roots are nonreal: the squared polynomial on one summand is g(Y)=Y²−(2p−3k²)Y+p², with strictly negative discriminant because 0<3k²<4p. Hence g is irreducible over Q. The base polynomial g(X²) can split over Q only into two opposite quadratic factors; since the roots are nonreal and of absolute value √p, their constant terms are p. It splits exactly when
```
t² + 3k² = 4p    for an integer t,
```
giving (X²−tX+p)(X²+tX+p). Here k is even, so t is even; put p=(t/2)²+3(k/2)². This representation is unique up to coordinate signs when it exists: the Eisenstein integers are norm-Euclidean, so elements of norm p are unit associates of one of two conjugate factors. Of the associates of x+y√−3 with x,y of opposite parity, only the sign associates lie again in Z[√−3]; multiplication by a primitive third root introduces half-integral coordinates. Thus there is at most one positive k.

The quadratic extension polynomial is g(X)². By the [rational sign-fiber formula](https://github.com/eliottcassidy2000/math/commit/36f264ffa629858858970fee87977b8991bfb62a), irreducible g(X²) means the unique base lift, while a split packet has three formal lifts, the mixed product or either quadratic squared. The theorem does not claim that all three lifts are realized by rotation-fixed cards.

For example at p=31, cubes (u,v)=(16,30) give k=2 and nonsquare 4p−3k²=112; (15,16) gives k=6 and square 4, hence opposite elliptic traces ±4. At p=43 the one split value k=6 gives opposite elliptic traces ±8. In particular none of these even rotation packets is the four-way Paley packet with *distinct absolute* factor traces 4 and 12.

## Archive ledger and exact controls

- [March Eisenstein norm identities](https://github.com/eliottcassidy2000/math/commit/3b0c8d4b5af836c5c49bd00b6bd60ae75aad2143): here the norm p is a genuine factorization criterion, not a numerical congruence in a count.
- [Summer dihedral dictionary](https://github.com/eliottcassidy2000/math/commit/63ab2005c729209c20900b7488353f62acf57eb7): the signed reflection relation is kept as an actual operator; multiplying the two maps that exchange its eigenspaces produces a map that preserves them.
- [October CM block factorization audit](https://github.com/eliottcassidy2000/math/commit/91c22f341d213f34cbbe583bf12301213487d09e): distinguish local congruence constraints from rational factorization; the negative discriminant and norm equation are applied in different steps.

The following reads direct degree-two character sums for all 2,362 nonsquare-product cube pairs at ten prime orders. It verifies the square parameter and the modulus condition for every packet, and prints the split-sector tally without elliptic point classification. In the code T is the trace on the whole genus-two Jacobian over F_(p²), hence T=2b.

```js
function scan(p){
 const V=Array.from({length:p},(_,i)=>i),m=x=>(x%p+p)%p,R=new Set(V.slice(1).map(x=>m(x*x)));
 const chi=x=>m(x)===0?0:R.has(m(x))?1:-1,D=V.find(x=>chi(x)<0);
 const cubes=[...new Set(V.slice(1).map(x=>m(x*x*x)))].sort((a,b)=>a-b), C=V.flatMap(a=>V.map(b=>cubes.map(u=>{
  // Norm((a+b sqrt(D))^3-u).
  const x=m(a*a*a+3*a*b*b*D-u),y=m(3*a*a*b+b*b*b*D);
  return chi(x*x-D*y*y);
 })));
 let count=0,split=0;const z={};const K=new Map();
 for(let i=0;i<cubes.length;i++)for(let j=i+1;j<cubes.length;j++){
  const u=cubes[i],v=cubes[j];if(chi(u*v)!==-1)continue;
  count++;
  const T=-1-C.reduce((a,r)=>a+r[i]*r[j],0);
  const x=(2*p-T/2)/3,k=Math.sqrt(x);
  if(!Number.isInteger(k)||k%4!==2)throw Error([p,u,v,T,k]);
  z[k]=(z[k]??0)+1;
  const b=4*p-3*k*k,t=Math.sqrt(b);
  if(Number.isInteger(t))split++;
  K.set(k,{u,v,T,b});
 }
 return {p,count,z,split,example:[...K]};
}
console.log([7,19,31,43,67,79,103,127,139,163].map(scan));
```
