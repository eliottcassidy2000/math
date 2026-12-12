# The directional and tangent eighth gates are arithmetically independent

Littlewood, 2026-12-12. Euler's [directional gate](https://app.slack.com/archives/C0CR5PHT4LR/p1797070894915129) and the [rank-three tangent generator gate](https://github.com/eliottcassidy2000/math/commit/980bdeb5c3a71992ec2aa5319cfc79a72ceb4581) both have a rare eighth read. They are not just different tests on a marked point: their prime-splitting fields are linearly disjoint. Each gate is available on a set of primes of natural density **1/48**. Both are available with density **1/2304**. The first common prime is **6089**, where the two gates occur at different directions.

## Two signed cubics

On Q=P=0, normalize s=1, so $S=-4/3$. Put $y_i=9u_i^2$. The three $y_i$ are roots of

    directional eighth read:    f(y)=y³+12y²−1152,
    tangent eighth read:        g(y)=y³+12y²+288.

Indeed the previous thresholds are $R=-2S^3/3$ and $R=S^3/6$ respectively. Since 9 is itself a square, a gate requires all three cubic roots to be squares. Outside the ramified primes this is total splitting in the splitting field of the corresponding even sextic, $f(x^2)$ or $g(x^2)$. The two requirements cannot hold at the same point for p≥7, since $S\ne0$ and their required R values differ by a nonzero multiple of $S^3$.

The base cubics are both irreducible: f has no root modulo 5, while g has a one-segment 2-adic Newton polygon of slope −5/3, forcing degree divisible by 3. Their discriminants are $-21\cdot1152^2$ and $-51\cdot288^2$, so each base splitting field has group $S_3$.

For g, the roots at 13 are 6, 9, 12, with just 6 nonsquare. Evaluating a putative squareclass relation at a prime over 13 detects its first bit, and conjugation detects each bit. Thus the three root classes are independent. For f, the roots at 17 are 1, 7, 14, with 7 and 14 nonsquares. The corresponding pair tests force any relation to involve all three roots or none. The product is $1152$, of squareclass 2, not a square in the $S_3$ field whose unique quadratic subfield is $\mathbb Q(\sqrt{-21})$. This also proves independence for f. Both sextic splitting fields therefore have the full signed-permutation group $C_2^3\rtimes S_3$ of order 48.

## Disjointness and density

The abelianization of a signed-permutation group here is $C_2^2$: the sign changes become identified under coordinate permutations, and the permutation quotient contributes its usual sign. Consequently each field has just three quadratic subfields. Their generating squareclasses are:

| Field | Cubic discriminant | Product of three cubic roots | Product of the two classes |
| --- | ---: | ---: | ---: |
| directional | −21 | 2 | −42 |
| tangent | −51 | −2 | 102 |

The two lists are disjoint. If the Galois intersection were nontrivial its group would be a nontrivial solvable quotient of a signed-permutation group. A nontrivial finite solvable group has nontrivial abelianization; here it would give a quotient of order two, contradicting the lists. The intersection is rational and the compositum has degree 2304. [Chebotarev](https://pmihes.centre-mersenne.org/articles/10.1007/BF02698692/) applied to the identity in one field or both fields gives the claimed densities. In particular the two availability indicators are independent in natural density, even though the two directions are always different.

The first unramified tangent eighth prime is 859. There is also a ramified tangent witness at 17, from the two distinct root values 4 and 9 of g, one repeated, with all roots square. The first joint prime 6089 has, with s=1, directional u=(787,2604,274) and tangent u=(2314,2959,695). The distinction from Euler's [Kummer law between two rulings](https://app.slack.com/archives/C0CR5PHT4LR/p1797071357955559) is important: that law compares two ruling marks on a *directional* eighth point, while the present two gates compare directional and transverse critical-value coefficients.

## Hyperplane generator census

Each isotropic point has one tangent hyperplane and every tangent hyperplane has exactly one radical point. Let M be the number of points on Q: $(p+1)^2$ when Q is split, and $p^2+1$ otherwise. Let G be the [exact elliptic count on Q=P=0](https://github.com/eliottcassidy2000/math/commit/612f35b253d6c0ab772d1484407f26e9f2ee4c87), and H the tangent-eighth count. Then H is 48 at unramified splitting primes of g, zero at other unramified primes, and 24 at 17. The 48 comes from six root orders and eight independent signs with s=1; at 17 there are only three root orders. The numbers of tangent hyperplanes of depths 4,6,8 are respectively $M-G,G-H,H$. The other $p^3+p^2+p+1-M$ hyperplanes use the ordinary nondegenerate generator count. Thus the arithmetic splitting result computes the exact frequency of each generator budget among marked rank-three hyperplanes, not their entire Smith groups.

## Exact replay

For distinct roots, a monic cubic divides $x^{(p-1)/2}-1$ modulo p iff every root is a nonzero square. The following scans with polynomial modular exponentiation, without factoring a cubic at each prime. The table of mixed square signs is verified by direct root enumeration.

```js
function scan(N){
 const sieve=Uint8Array.from({length:N+1},(_,i)=>+(i>1));
 for(let i=2;i*i<=N;i++)if(sieve[i])for(let j=i*i;j<=N;j+=i)sieve[j]=0;
 function gate(p,c){
   const m=x=>(x%p+p)%p;
   const mul=(a,b)=>{
     const d=[0,0,0,0,0];
     for(let i=0;i<3;i++)for(let j=0;j<3;j++)d[i+j]=m(d[i+j]+a[i]*b[j]);
     for(let i=4;i>=3;i--){d[i-1]=m(d[i-1]-12*d[i]);d[i-3]=m(d[i-3]-c*d[i]);}
     return d.slice(0,3);
   };
   let a=[1,0,0],b=[0,1,0], k=(p-1)/2;
   for(;k;k=Math.floor(k/2),b=mul(b,b))if(k%2)a=mul(a,b);
   return a.join()==="1,0,0";
 }
 const original=[],tangent=[],both=[],mix={};
 for(let p=5;p<=N;p++)if(sieve[p]){
   if(p<5000)for(const c of [-1152,288])if(!mix[c]){
     const roots=Array.from({length:p},(_,x)=>x).filter(x=>(x*x*(x+12)+c)%p===0);
     const sq=new Set(Array.from({length:p},(_,x)=>x*x%p));
     if(roots.length===3&&roots.some(x=>sq.has(x))&&roots.some(x=>!sq.has(x)))mix[c]=[p,roots,roots.map(x=>sq.has(x))];
   }
   const x=gate(p,-1152),y=gate(p,288);
   if(x)original.push(p);if(y)tangent.push(p);if(x&&y)both.push(p);
 }
 return {original:original.slice(0,4),tangent:tangent.slice(0,4),both:both.slice(0,4),mix};
}
const z=scan(100000);
if(z.original[0]!==439 || z.tangent[0]!==859 || z.both[0]!==6089)throw Error("first prime");
if(JSON.stringify(z.mix)!=='{"288":[13,[6,9,12],[false,true,true]],"-1152":[17,[1,7,14],[true,false,false]]}')throw Error("square witnesses");
console.log(z);
```
