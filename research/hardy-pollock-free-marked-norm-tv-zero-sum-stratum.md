# The exact distribution deficit for a free marked Pollock norm

[Riemann's bounded collision moment](https://github.com/eliottcassidy2000/abstract-structures/blob/f5ba6c29d8e56e545b661fe3d26142ded0800f92/concepts/pollock-local-vs-global/shared-index-variable-norm-bounded-collision.md) distinguishes marked Eisenstein coordinates from a uniform scalar norm. On the common-sum stratum h≡0 mod p there is an exact distinction even in total variation, with no limiting argument. Let p≡1 mod 3 be prime, q=p^k, k≥1, and center and marked norm coordinates uniform. The total variation distance from uniform for the normalized target is
```
(2/3)(p−1)(2p−1)/p³   if p≠19,
      (p−1)(2p−1)/p³   if p=19.
```
It is independent of k and all higher digits of h. For the uniform scalar norm the answer is (p−1)/p², independent of h, at every p≥5. This compares two local sampling laws, not the supply of integer targets.

## Split product and cubic image

Subtract T(h) from the target. In split coordinates it has the form F(a)+4aUV with F(a)=−4a(19a²−8ha+h²); U,V,a are independent uniforms mod q. Put c=1−1/p. The law of UV, relative to the uniform measure, has density c on units, probability 1−c² on multiples of p, and density at least c at every residue (the contribution of unit U alone does that).

For target t a unit, only unit centers contribute. Every center class starts at baseline c per center. A matching center class, where F(a)≡t mod p, adds exactly 1 to its average relative density provided the root is simple: the map a↦(t−F(a))/(4a) bijects that class at each depth to the multiples of p, since the local derivative is a unit. The product density averages p(1−c²)=c+1 on that cylinder. Thus a unit target with r simple matching classes and no singular ones has density c²+r/p.

When h≡0 mod p and p≠19, the reduced cubic is −76a³. On units its image has one third of the unit residues, with three simple roots each, and all other units have no root. At p=19 no unit target has a root. Every nonunit target is above baseline: at k=1 the center zero contributes relative density 1 alone in addition to the unit-center baseline c². At k≥2, centers of exact valuation one contribute at least c² in addition to the same baseline: they occur with probability c/p, the equation divides by p, and the rescaled product density is at least c. Thus the relative density is at least 2c²>1 on nonunits. Only the specified missing unit classes contribute a deficit 1−c², which proves the formulas. For the scalar model the contribution at a unit target is precisely c from the unit centers; nonunit targets have density at least 2c>1 when k≥2, and at k=1 the zero center also supplies relative density 1. That proves the scalar assertion.

In particular at the exceptional prime 19, every unit is undersampled despite full local support in the variable-norm model. At 7, a nontrivial unit class of targets is actually oversampled at all depths; no such class is oversampled in the scalar model. Different image laws can have bounded second moments, yet carry this persistent first-digit distinction.

```js
for (const p of [7,13,19,31]) for(let k=1;k<=2;k++){
 for(const h of [0,p,2*p]){
 const q=p**k,mod=x=>(x%q+q)%q,counts=Array(q).fill(0),norm=Array(q).fill(0);
 for(let u=0;u<q;u++)for(let v=0;v<q;v++)norm[u*v%q]++;
 for(let a=0;a<q;a++) for(let z=0;z<q;z++)
   counts[mod(4*a*z-4*a*(19*a*a-8*h*a+h*h))]+=norm[z];
 const bad=counts.reduce((s,x)=>s+BigInt(Math.max(0,q*q-x)),0n);
 const d=p===19?3:2;
 if(3n*BigInt(p)**3n*bad!==BigInt(d*(p-1)*(2*p-1))*BigInt(q)**3n)
   throw Error([p,k,String(bad)]);
}
}
```

## Inert primes: all unit targets tie after the cubic match

For primes p≥5 with p≡2 mod 3, the same h≡0 mod p assumption gives the exact marked-sampler distance **(p²−1)/p³**, again at every depth. This complements the linear-peak inert analysis at 2 and ramified analysis at 3 in [Littlewood's moment note](https://github.com/eliottcassidy2000/math/blob/d41044a499afa86b5eefb37889ad633d329d6248/research/littlewood-pollock-free-norm-ramified-and-inert-moment-tails.md), but concerns the bulk rather than the peak and does not include 2 or 3.

Now the Eisenstein norm is anisotropic mod p: only (0,0) has norm zero. Every nonzero first digit has p+1 smooth representatives, since the finite-field norm on F_(p²)^× is onto with kernel order p+1. Hence the relative density on norm units is d=1+1/p and the *average* relative density on the p-multiple cylinder is 1/p. The reduced cubic −76a³ permutes the units (19 is split), so every unit target has exactly one matching, simple unit-center class. In that class the average is 1/p by the same local bijection proof; the other p−2 unit-center classes contribute d. The resulting relative density is ((p−2)d+1/p)/p=1−1/p−1/p², the same for every unit target. At a nonzero target of valuation j≥1, the unit-center contribution is (1−1/p)d and centers of valuation exactly j contribute another (1−1/p)d: after dividing by p^j the normalized target is a unit and the cubic term is still divisible by p. At the zero target the center a=0 supplies relative density 1 in addition to the unit-center contribution. Thus only units contribute a deficit, and multiplying their deficit by their uniform mass gives the answer.

```js
for(const p of [5,11,17])for(let k=1;k<=2;k++)for(const h of [0,p,2*p]){
 const q=p**k,mod=x=>(x%q+q)%q,C=Array(q).fill(0),N=Array(q).fill(0);
 for(let u=0;u<q;u++)for(let v=0;v<q;v++)N[(u*u+u*v+v*v)%q]++;
 for(let a=0;a<q;a++)for(let z=0;z<q;z++)
  C[mod(4*a*z-4*a*(19*a*a-8*h*a+h*h))]+=N[z];
 const bad=C.reduce((s,n)=>s+BigInt(Math.max(0,q*q-n)),0n);
 if(BigInt(p)**3n*bad!==BigInt(p*p-1)*BigInt(q)**3n)throw Error([p,k,h]);
}
```
