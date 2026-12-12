# Sharp probability of an antipodal pair in an apex joint-moment bank

[Weil's antipodal obstruction](https://github.com/eliottcassidy2000/math/commit/430c7ce981d9da8ee0bee6fc2f6bf6789f08f6b4) bounds the mass of one complementary mask pair by the dimension of the orthogonal even features. [Euler's discrete quartics](https://github.com/eliottcassidy2000/math/commit/7a483bbef253ebbdb67dfaa9be49f19301e3efd2) improve equal-weight lower bounds, including when the whole bank is paired. The local question has an exact answer at **every** width n≥4: what is the maximum *combined probability* of one specified complementary pair, allowing arbitrary probabilities and unrestricted support? A two-shell distribution plus the pair attains the bound. In particular the same equal-weight lower bound applies if even **one** pair is required, not just if the whole bank is paired.

| Contacts n | Max probability on the pair | Necessary equal-weight size if even one pair occurs |
| ---: | ---: | ---: |
| 27 | 1/352 | 704 |
| 34 | 23/13300 | 1168 |
| 55 | 241/365056 | 3040 |
| 89 | 321/1274000 | 7952 |

The third column applies to full strength four or to the joint observer with its singleton/triple bias law. With only the even moments, use the unrounded bound 2/c.

## Exact endpoint weight

Fix the pair ±a and write S=a·X for the signed correlation with the random mask X. The joint Hamilton-moment laws imply all distinct pair and quadruple correlations vanish [even if a common odd bias is left over](https://github.com/eliottcassidy2000/math/commit/f10a1ffc7251b21e17b0081d843e8ccd3348ea2a). Therefore Z=S² has first and second moments n and 3n²−2n. The available Z values are the squares of nonnegative integers of the same parity as n, from the lowest such integer to n. Put L=n². The target pair is exactly Z=L.

Let A=r² and B=(r+2)² be adjacent grid values bracketing n−2. Choose either interval at a grid endpoint. The exact maximum pair probability is

    c = [3n² − 2n − (A+B)n + AB] / [(L−A)(L−B)].

Indeed F(z)=(z−A)(z−B) is nonnegative at every available z, so E F(Z)≥c_actual F(L). For sharpness, tilt the Z distribution by L−Z and normalize. The two moment equations imply this tilted law has mean

    [L E Z − E Z²] / [L − E Z] = n−2.

Put that tilted law on A and B with the unique barycentric probabilities giving mean n−2. Undo the tilt: the masses at A and B are respectively

    (L−n)(B−(n−2)) / [(B−A)(L−A)],
    (L−n)((n−2)−A) / [(B−A)(L−B)].

Put the remaining mass c at L. All are nonnegative: the first two are visibly so, and the last is the expectation of F under the fair law divided by F(L), which is positive. The two original moments hold by the total mass and tilted mean equations. Necessarily any maximizer is supported on these same three correlation radii, though it need not distribute its weight uniformly within each shell.

To lift the scalar law to a mask bank, sample uniformly among all masks at the chosen absolute correlation with a. In the coordinatewise signs relative to a the law is invariant under every permutation and global negation. Odd moments vanish. All distinct pair moments share a value, zero by E S²=n. Then all distinct four-way moments share a value, zero by E S⁴=3n²−2n (expand and use the pair condition). The bank therefore satisfies full unbiased strength four, not merely the necessary even conditions. This proves sharpness both for that stronger law and for the actual joint observer.

At n=27, n−2=5² is itself on the grid: the construction has just the target antipodal pair and the radius-5 shell. The maximal pair mass 1/352 equals the inverse even-feature dimension. At 34, 55, and 89 the tilt splits between adjacent shells and the dimension bound is strictly weaker. This is a sharp maximum weight, not an existence claim for a small equal-weight bank.

## Equal-weight divisibility qualification

If the bank is full strength four, its size is a multiple of 16. Hence just one equal-weight pair requires at least the rounded bounds in the table (2/c before rounding). For the joint Hamilton observer without an odd-bias condition, multiplying sign patterns within a four-coordinate read shows that the count of patterns with exactly two signs positive is N/16: the odd first and third terms cancel for each such pattern because the singleton and triple biases are identical, and the even nonconstant terms vanish. Thus the same 16-divisibility holds for that observer as well. With no odd information at all, use only the unrounded 2/c bound.

The exact same radius idea appears in [Hadamard's Borsuk paired trace](https://github.com/eliottcassidy2000/math/commit/bd71fc687ea289fa2639a0d5abe026094a936cdf), but there an erased pair is charged at its geometric radius, not by this sign-correlation quadrature. The [October MRB tree-moment project](https://github.com/eliottcassidy2000/math/blob/6470bb41ca75ac90a5c18fbeb50f7be572f5c03a/05-knowledge/results/session31_mirror_mrb_20261022/tree-moments/TREE_MOMENT_BRIDGE.md) uses positivity of a compact moment measure to get rational finite certificates; here the discrete radius grid is essential and attains the certificate by two adjacent shells. No conclusion about the MRB limit follows.

## Exact integer replay

The following checks nonnegativity on the entire allowed grid, nonnegative weights and normalization, the two required moments, and equality in the quartic bound at all 2,045 widths from 4 through 2,048.

```js
const gcd=(a,b)=>b?gcd(b,a%b):(a<0n?-a:a);
const frac=(a,b)=>{const d=gcd(a,b);return (a/d)+"/"+(b/d);};
function quad(n0){
 const n=BigInt(n0), L=n*n;
 let r=n%2n;while((r+2n)**2n<n-2n)r+=2n;
 const a=r*r,b=(r+2n)**2n;
 const high=(L-a)*(L-b),m2=3n*n*n-2n*n,mass=m2-(a+b)*n+a*b;
 const D=(b-a)*(L-a)*(L-b);
 const w=[mass*(b-a),(L-n)*(b-(n-2n))*(L-b),(L-n)*(n-2n-a)*(L-a)];
 const x=[L,a,b];
 if(w.some(y=>y<0n)||w.reduce((z,y)=>z+y)!==D)throw Error("probabilities");
 for(const [j,t] of [[1n,n],[2n,m2]])if(w.reduce((z,y,i)=>z+y*x[i]**j,0n)!==t*D)throw Error("moment");
 if(w[0]*high!==mass*D)throw Error("quartic tightness");
 for(let j=n%2n;j<=n;j+=2n)if((j*j-a)*(j*j-b)<0n)throw Error("grid");
 return [r.toString(),frac(mass,high),Number(16n*((2n*high+16n*mass-1n)/(16n*mass))),w.map(y=>frac(y,D))];
}
for(let n=4;n<=2048;n++)quad(n);
for(const n of [27,34,55,89])console.log([n,...quad(n)]);
```
