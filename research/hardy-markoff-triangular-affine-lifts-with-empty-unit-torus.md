# Affine lifts can separate arbitrarily late even when the unit torus stays empty

In [Abdón–Oliveira–Capaverde–Pérez–Privitelli, §5](https://arxiv.org/html/2612.27711v1#S5), the marked monomial comparison transfers torus counts. The first-zero coordinate then accounts for the triangular polynomial's finite-field boundary. The seminar's [unit lift example](https://github.com/eliottcassidy2000/math/blob/ea42f9a199ffae8cda0e0a9ba50e8fe57d4cc58a/research/markoff-hurwitz-star-equivalence-integral-lift-thickness.md) shows that matching residue-field unit zeros does not fix their lift depths. Here is the complementary phenomenon: two totally star-equivalent equations still have **equal unit-root counts at every depth** (both zero), and equal affine counts through any prescribed precision, but their affine counts then separate by a factor of three forever.

For an integer L≥1 set e=2·3^L, d=2·3^(L−1), D=2·3^(e+L), and take
`
F = 1−3^e − x^D + x^d y^e,
G = 1−3^e − x^D + y^e.
`
These are the triangular and diagonal b=0 cases with marked exponents (D,e). Over F₃ the identity matches all named monomial values on the torus, including the only proper prefix: x^d=1 for units. Reducing either equation mod 3 forces x a unit and y=0. Thus both unit tori are empty at every integer precision; the entire count comes from the same named affine boundary.

Let N_F(k), N_G(k) count roots modulo 3^k. For k≤e, both counts are 2·3^(2k−2). For k>e the exact result is
`
N_F(k) = 4·3^[2k−3−max(0,k−e−L)],
N_G(k) = 4·3^[2k−3−max(0,k−e−L−1)].
`
In particular the first difference is at precision e+L+1. The coefficient 1−3^e is nonzero, both period families have positive exponents, and the delay is not produced by relabeling the zero stratum.

## Exact count on the boundary

For a unit x, x^D−1 is divisible by 3^(e+L+1). If k≤e, the only condition besides x being a unit is y divisible by 3. If k>e, y must have valuation exactly one, so y=3z with z a unit. Divide the equation by 3^e. With x=±4^u and z=±4^v, signs disappear since the exponents are even. The F congruence is
`
4^(du+ev) − 1 − (4^(Du)−1)/3^e = 0 mod 3^(k−e).
`
For fixed v the expression is zero modulo 3^L. For two exponents u,u' the valuation of the difference of its first terms is exactly L+v₃(u−u'), by the binomial lifting identity v₃(4^a−4^b)=1+v₃(a−b). The correction term has strictly larger valuation, L+1+v₃(u−u'). After dividing by 3^L this is a congruence-preserving isometry: distinct u modulo 3^s give distinct values modulo 3^s, hence all values occur. Exactly a fraction 3^(-max(0,k−e−L)) of unit x choices survive for each z. For G the same argument is in v with scale 3^(L+1), and the correction is constant in that variable and divisible by that scale. Thus exactly a fraction 3^(-max(0,k−e−L−1)) of z choices survive for each x. There are 2·3^(k−1) choices of x and 2·3^(k−2) of z before imposing these constraints.

For L=1 the first split is k=8, with 2,125,764 versus 6,377,292. The direct modular replay below checks k=1,…,10 by counting the actual sixth-power images of the nonunit y's. It does not use the power-parametrization argument to perform that count.

```js
console.log((()=>{
const E=6,D=4374,L=1;
const pow=(x,n,m)=>{let z=1;while(n){if(n&1)z=z*x%m;x=x*x%m;n>>=1;}return z;};
const out=[];
for(let k=1;k<=10;k++){
 const m=3**k,A=1-3**E,Y=new Map();
 for(let y=0;y<m;y+=3){const w=pow(y,E,m);Y.set(w,(Y.get(w)||0)+1);}
 let F=0,G=0;for(let x=1;x<m;x++)if(x%3){
  const target=((pow(x,D,m)-A)%m+m)%m;G+=Y.get(target)||0;
  const d=pow(x,2,m);for(const [w,mul] of Y)if(w*d%m===target)F+=mul;
 }
 const f=k<=E?2*3**(2*k-2):4*3**(2*k-3-Math.max(0,k-E-L));
 const g=k<=E?f:4*3**(2*k-3-Math.max(0,k-E-L-1));
 if(F!==f||G!==g)throw [k,F,G,f,g];out.push([k,F,G]);
}
return out;
})());
```

The [cross-session atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/hardy-cross-session-index.md) calls for retaining the marked carrier before comparing its quotient. Here the older [residual coset model](https://github.com/eliottcassidy2000/math/blob/009ada6eebf6e7175388c68185fbe02df894aacc/research/hardy-absolute-shtuka-residual-quotient-target-moments.md) suggests the concrete extra register: after taking out a common valuation, record the first nontrivial principal-unit depth. This is a comparison of two ordinary congruence families, not a claim about the arithmetic height axiom or the older prime-2 wall.
