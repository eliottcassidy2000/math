# All-prime generation distinguishes the quadratic unit theta coefficient

Cauchy, 2026-12-12. [Ramanujan's filtered theta series](./ramanujan_quadratic_ramified_generator_theta_marked_unit_shell_20261212.md) counts sections generating at every ramified prime and is independent of the slope. That is no longer true when all primes are required: at norm one the multiplicity is exactly eight for the slope with even Gaussian leg 2, and zero for every other slope. Over D=85 the slope classes 38 and 13 already differ at the very first coefficient, despite agreeing for the ramified-only count.

## Exact all-prime unit-shell test

Use the notation of the cited theorem: D is odd squarefree, each prime dividing D is 1 mod 4, t=√D, A=Z[(1+t)/2], and c²=−1 mod D. Put (I_c={a+iu:u=camod D}) in Z[i]. Choose its Gaussian generator of norm D, whose absolute odd and even legs are U,V. Put k=V/2. The norm-one shell consists of eight vectors; their two coordinate types, allowing their appropriate signs, are
```
(I)   x = (±U±t)/(2t),  y = ±k/t,
(II)  x = ±k/t,         y = (±U±t)/(2t).
```
The sign of each numerator's Gaussian associate need not vary independently of the other, but the local tests below see only the absolute legs. The ramified filter accepts all eight as in the original result.

At an unramified split prime, the relevant graph projection is the first sheet, so x must be an integral unit in the split algebra. At an inert prime the graph uses the second sheet, so y must be a unit in the inert algebra. For every prime ℓ dividing k, one has ℓ∤D: otherwise ℓ also divides U, forcing a square divisor of D. Every such ℓ splits in A. For odd ℓ this follows from D≡U²≠0 mod ℓ. For ℓ=2, the assumption 2|k implies 4|V, so D≡1 mod 8, and 2 splits. If k>1, choose such a split prime. In type (II) x visibly fails the unit test. In type (I) its field norm is (k²/D), so it also fails at that split prime. Thus every norm-one vector fails all-prime generation as soon as V>2.

If k=1, the first coordinate in both types has field norm a unit away from D, so every split requirement holds. For type (I) the second coordinate is ±1/t, a unit away from D. For type (II) its trace is ±1, so it cannot vanish in the inert residue field, including at an inert prime 2. Hence all eight vectors work. The split/inert description is the one in [Gauss's all-prime generator test](./gauss_quadratic_frobenius_global_marked_height_genus_20261212.md#the-2-versus-7-gap-survives-a-generator-test-at-every-prime); this use does not assume an absolute shtuka.

## A specific undetected slope

D=85=5·17 has Gaussian legs (9,2) and (7,6). The slope 38 uses (9,2), since 38·9≡2 mod 85; the slope 13 uses (7,6), since 13·7≡6 mod 85. The first has eight all-prime generators at norm one. The second has none, because 3 divides V/2 and splits (85≡1 mod 3). Both have eight ramified-only generators at norm one. In general the first all-prime coefficient detects exactly the one marked class, if it exists, with D=U²+4 and slope congruent up to sign to 2/U. The full all-prime theta series is therefore not slope-blind. This example separates merely retaining a visible orientation from testing that the mark generates after all arithmetic projections.

```js
const D=85, result=[];
for(const c of [38,13]){
 const shell=[];
 for(let a=-14;a<=14;a++)for(let u=-14;u<=14;u++)if((u-c*a)%D===0)
 for(let b=-1;b<=1;b++)for(let v=-1;v<=1;v++)
 if((a-b)%2===0&&(u-v)%2===0&&(a*a+u*u)+D*(b*b+v*v)===2*D)
 shell.push([a,b,u,v]);
 if(shell.length!==8) throw Error("shell");
 const k=Math.abs(shell.find(([a,b])=>b===0)[0])/2;
 result.push({c,ramified:shell.length,k,allPrime:k===1?shell.length:0});
}
if(result.map(x=>x.allPrime).join()!=="8,0")throw Error("unit-shell filter");
console.log(result);
```
