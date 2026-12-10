# The exact 3-adic image of the joint Pollock moments

For five offsets z_i∈Z₃ with Σz_i=0, set A=Σz_i²/2 and B=Σz_i³/6. The latter is the integral polynomial e₃(z)/2 by Newton's identity. These are the two moments in the fixed-center Pollock chart: for F(x)=36x³−x one has ΣF(M+z_i)=5F(M)+216(3MA+B). This fills the p=3 case left out of [the joint image theorem for p>3](https://github.com/eliottcassidy2000/math/blob/6d77892ddb4fa2d4340afc7eab53ec6c53ecd5bb/05-knowledge/results/pollock_joint_moment_bring_curve_local_image_20261210.md).

**Exact criterion.** The pair (A,B) belongs to the image if it is (0,0), or if repeated weighted division (A,B)→(A/9,B/27), made only when both divisions are integral, reaches one of the following primitive bands:

1. B≡0 mod 3 and A≠0 mod 3;
2. A≡1 mod 3 and B≡±1 mod 9;
3. A≡0 mod 3 and 2B≡±(A−5) mod 9.

The bands are disjoint and cover 30 of the 81 pairs modulo 9. The Haar support measure is exactly (30/81)/(1−3^-5)=45/121. This is support under uniform independent **target moments**, not a representation-weighted measure. There are obstructions arbitrarily deep: (9^j,27^j) is admissible while (9^j,4·27^j) is not, although they agree modulo 3^(3j+1) in both coordinates.

## Reductions and the correct one-digit loss

Up to permutation and negation, the only residue patterns with sum zero are

| Residues | Mod-3 moment pair |
| --- | --- |
| 0,0,0,0,0 | (0,0) |
| 0,0,0,1,−1 | (1,0) |
| 0,1,1,−1,−1 | (2,0) |
| 0,0,1,1,1 | (0,−1), and its negation in B |
| −1,1,1,1,1 | (1,−1), and its negation in B |

For the last two rows, take exact sum-zero representatives w=(0,0,1,1,−2) and w=(−4,1,1,1,1). The middle two rows have three distinct residues, hence the matrix of derivatives of Σz_i,A,B has rank three by the Vandermonde determinant (the rows are 1,z_i,z_i²/2 on the sum-zero slice, using the cubic expansion or e₃/2). Their pairs therefore lift freely by multivariate Hensel. In the first row every coordinate is divisible by 3, forcing weighted division; conversely rescale any solution after such a division. The all-zero pair is realized by the zero vector.

For the other rows, let r,s be the two residues (lifted to 0,1 or −1,1 respectively), λ=(r+s)/2, and z=w+3u with Σu=0. Write A₀=A(w), B₀=B(w). The following normalized outputs are integral polynomials on that slice:

    F(u)=(A−A₀)/3 = Σw_i u_i + (3/2)Σu_i²,
    G(u)=(B−B₀−λ(A−A₀))/9
       = Σ[(w_i²−(r+s)w_i+rs)/6]u_i
         + (1/2)Σ(w_i−λ)u_i² + (1/2)Σu_i³.

In the linear term the numerator is divisible by 3, and adding rs does not change the sum. Thus the residue chart forces A≡A₀ mod 3 and B≡B₀+λ(A−A₀) mod 9. Substituting (A₀,B₀,λ)=(3,−1,1/2) and (10,−10,0), then negating z where appropriate, gives bands 3 and 2 exactly. It remains to show that every normalized target (F,G) lifts, including at a critical value of the quadratic part.

## The two group charts have enough transverse directions

Modulo 3 the first normalized output F fixes the group sums of the r- and s-coordinates, since Σu=0 and s−r is a unit. On this affine plane, the cubic sum in G vanishes as a function (u³=u in F₃), and its derivatives are zero too. So the remaining dependence is quadratic plus linear. It suffices to solve G=g with nonzero derivative in some internal group direction, since F has nonzero derivative across groups. A unit minor then lifts the normalized outputs ([multivariate Hensel](https://home.cs.colorado.edu/~jgrochow/hensel-notes.pdf)).

* **Group sizes 2+3.** Keep the group sums fixed and vary in directions (1,−1) in the zeros and (1,−1,0) in the triple. On this two-plane the quadratic part is −t²/2+v²/2, a split binary form over F₃. Complete the squares to remove both linear terms. Every value of a split form has a regular point: in product coordinates select (1,c), including at c=0. No need to control the remaining direction in the triple.
* **Group sizes 1+4.** The singleton is fixed; in the four-group the sum-zero space has dimension three. The form is a unit times Σu_i², nondegenerate on that slice since 4 is a unit. After translating away linear terms, a nondegenerate ternary quadratic has a nonzero isotropic vector over F₃ (diagonalize and either cancel opposite signs with two entries, or use three entries when all signs agree). A nonzero isotropic vector splits off a hyperbolic plane, so every value again has a regular point.

This proves sufficiency in both residue charts, so the recursion is exact. The primitive bands exclude (0,0) modulo 3, while the recursion scales by 3^-5 in Haar measure; the geometric series gives 45/121.

## On the scalar Pollock line

The thin joint support does not block any K=3MA+B over Z₃. More precisely if K is a unit, the Haar fraction of A∈Z₃ that works is

    1/9 + (1/3) 1_{K−3M≡±1 mod 9}.

Indeed the third band selects exactly one A residue mod 9 with A≡0 mod 3: solve A≡5±2K mod 9, using 3MA≡0 mod 9 there. The second band selects all A≡1 mod 3 or none; on that class 3MA≡3M mod 9. A≡2 never works for K a unit. If 3|K, then all unit A work, a fraction 2/3. This is exactly the fraction when 27∤K, since any additional A must be divisible by 9 and B by 27; when 27|K the extra cases come from the weighted recursion. These are local proportions, not real-shell or integral coverage.

## Archive transfers and exact replay

- [June cyclotomic Fejér certificate](https://github.com/eliottcassidy2000/math/commit/1070202813ce7abfc58f086ce0757e4fd9b8a729): look for an exact finite-field witness in the chart that needs it, rather than borrow an asymptotic average. Here the concrete hyperbolic witness prevents a false loss at target zero.
- [October Leech cusp next-shell audit](https://github.com/eliottcassidy2000/math/commit/882c60bf0cff0d6f8212c830b393fcc2859b7961): carry a certificate to the next shell instead of assuming first-shell success persists. Here the modulo-3 pattern can fail modulo 9, with arbitrarily deep scaled failures.
- [November odd-modulus root-change strong approximation](https://github.com/eliottcassidy2000/math/commit/4d9ee1db71e3aa254ee188803d2778f134eab86d): find the actual congruence directions at the bad prime before lifting. The tournament adjoint span does not transfer; the transverse directions in the two residue wings do.

The seminar's central rook result likewise suggested fixing the shared statistic before examining both wings, here fixing F before varying the within-group directions. And the marked-vs-unmarked arithmetic work suggests keeping the pair (A,B) until the end rather than inferring its support from the scalar K.

Exact full-image replay modulo 3, 9, 27, 81; observed 7, 31, 273, 2449 pairs. Sorted residues suffice by permutation symmetry (both outputs are Z₃-polynomials on the sum-zero slice).
```js
const mod=(a,q)=>(a%q+q)%q;
const primitive=(a,b)=>(b%3===0&&a%3!==0)
 ||(a%3===1&&(b===1||b===8))
 ||(a%3===0&&(mod(2*b-a+5,9)===0||mod(2*b+a-5,9)===0));
const disks=[];
for(let a=0;a<9;a++)for(let b=0;b<9;b++)if(primitive(a,b))disks.push([a,b]);
if(disks.length!==30)throw Error(disks.length);
for(const q of [3,9,27,81]){
 const actual=new Uint8Array(q*q);
 for(let a=0;a<q;a++)for(let b=a;b<q;b++)
 for(let c=b;c<q;c++)for(let d=c;d<q;d++){
  const e=-a-b-c-d;
  if(mod(e,q)<d)continue;
  const A=mod((a*a+b*b+c*c+d*d+e*e)/2,q);
  const B=mod((a**3+b**3+c**3+d**3+e**3)/6,q);
  actual[A*q+B]=1;
 }
 let count=0;
 for(let a=0;a<q;a++)for(let b=0;b<q;b++){
  let ok=a===0&&b===0;
  for(let u=1,v=1;u<q||v<q;u*=9,v*=27){
   const m=Math.min(q,9*u),n=Math.min(q,9*v);
   ok ||= disks.some(([r,s])=>mod(a-u*r,m)===0&&mod(b-v*s,n)===0);
  }
  if(+ok!==actual[a*q+b])throw Error([q,a,b,ok]);
  count+=+ok;
 }
 console.log(q,count);
}
```
