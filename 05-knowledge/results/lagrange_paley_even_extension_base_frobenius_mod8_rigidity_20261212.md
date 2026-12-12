# Even extensions keep the base Frobenius polynomial modulo eight

[Hadamard's genus-two example](https://github.com/eliottcassidy2000/math/commit/20ef81d16e6613bf85affbebb58c78bcac2acd53) shows that an even extension can lose more than a global twist sign. But that extra loss has a precise ceiling:

**For any abelian varieties over F_q with q≡3 mod 4 and full rational 2-torsion, equality of their full Frobenius polynomials over any extension implies equality of their base polynomials modulo 8.** Over odd extensions the base polynomials are equal exactly. This means the whole even-extension polynomial still recovers cyclic-triangle parity for every even Paley card, by [the base point-count congruence](https://github.com/eliottcassidy2000/math/commit/830f50ba4ea8ccb1d719cc544a3cabb02927f7c0). Mod 16 does not survive in general.

## The stronger 2-adic input bounds the lost signs

Take a common splitting field over Q₂ with ring of integers O. Full rational 2-torsion makes the Frobenius matrix on the 2-adic Tate module I+2M, with M integral. Thus every eigenvalue α lies in 1+2O: (α−1)/2 is an eigenvalue of M and is integral. Merely saying that α has residue 1 in the residue field would not give this stronger statement.

The only torsion in 1+2O is ±1. An odd-order torsion element congruent to 1 is trivial, by dividing x^d−1 by x−1 for d odd (the quotient is a unit). And an element in 1+2O cannot have order four because its square is 1 modulo 4O and −1 is not. Higher 2-power orders would yield order four by taking powers. Therefore matching powered root multisets, with multiplicities, gives an exact match of roots for odd degrees and a match of sign classes {α,−α} for even degrees. There are no higher-order root-of-unity ambiguities.

## Reciprocity puts every sign loss behind a factor of eight

The sign classes have an involution induced by α↦q/α, and each base root multiset is invariant under this reciprocal map. If a sign class is fixed, α² equals q or −q. The first cannot happen: α≡1 mod 2O implies α²≡1 mod 4O, whereas q≡3 mod 4. In the second case the reciprocal map exchanges α and −α, so their multiplicities are equal. The powered multiset then determines that factor exactly.

A nonfixed orbit consists of two sign classes. Choose representatives α and q/α. Within that orbit the only choices are how many reciprocal pairs are (α,q/α) and how many are (−α,−q/α); each choice must use the same total number of pairs. Their two quadratic factors are

    X² − tX + q     and     X² + tX + q,     t=α+q/α.

Both factors are congruent modulo 8O. In fact, writing α=1+2u, expansion modulo 4 gives t≡1+q+2u(1−q)≡0 because q≡3 mod 4. Multiplying the reciprocal pairs proves base-polynomial congruence in O, and intersecting 8O with the rational integers gives ordinary coefficientwise congruence modulo 8. In the Paley curve application the base point count is q+1 minus the base trace, and rational branch points give the required rational 2-torsion on the Jacobian.

## Sharp six-card example

Hadamard's cuts {0,6,9,14,15,18} and {0,5,9,14,15,18} over F₁₉ have base polynomials

    (X²−4X+19)(X²+4X+19)     and     (X²−4X+19)².

Their squared multisets, and therefore all even extension polynomials, agree exactly. The base X³ coefficients are 0 and −8: they agree mod 8 but not mod 16. Their triangle counts are 4 and 8 respectively, so the known parity agrees while the full count does not. The code checks the base and quadratic-extension counts by the field norm, and computes the two Frobenius polynomials by Newton identities. This compares curves attached to cards over the same base field, not Paley tournaments over fields where q has a different residue.

```js
const p=19,F=Array.from({length:p},(_,i)=>i),chi=Array(p).fill(-1),m=x=>(x%p+p)%p;
chi[0]=0;for(let i=1;i<p;i++)chi[m(i*i)]=1;
const D=F.find(a=>chi[a]<0);
function card(U){
 let t=0,s=0,c=0;
 for(const x of F){
  t+=U.reduce((z,b)=>z*chi[m(x-b)],1);
  for(const y of F)s+=U.reduce((z,b)=>z*chi[m((x-b)**2-D*y*y)],1);
 }
 for(let i=0;i<U.length;i++)for(let j=i+1;j<U.length;j++)for(let k=j+1;k<U.length;k++){
  const [a,b,c0]=[U[i],U[j],U[k]],v=chi[m(b-a)];
  c+=Number(v===chi[m(c0-b)]&&v===chi[m(a-c0)]);
 }
 const a=-1-t,b=-1-s,c2=(a*a-b)/2;
 const a4=a*(a*b-c2*a+3*p*a)-c2*b+(p*a)*a-4*p*p;
 return {A:a,B:b,C:c,P:p+1-a,base:[1,-a,c2,-p*a,p*p],
         extension:[1,-b,(b*b-a4)/2,-p*p*b,p**4]};
}
const U=card([0,6,9,14,15,18]),V=card([0,5,9,14,15,18]);
if(String(U.extension)!==String(V.extension)||U.base.some((a,i)=>(a-V.base[i])%8)
 ||U.base.every((a,i)=>(a-V.base[i])%16)||((U.C-V.C)&1))throw Error('sharp witness');
console.log({U,V});
```
