# A forward Collatz word has a three-root correction on the inverse elliptic clock

December 12, 2026. The inverse Collatz delay carries the principal-unit group law ⊙ on Z/3^r. The [nine-to-27 break](https://github.com/eliottcassidy2000/math/blob/138f9653e47a0a3d298f419f97bb16c34acf1983/05-knowledge/results/lagrange_collatz27_inverse_moore_carousel_elliptic_dictionary_20261212.md) for a single odd step extends to arbitrary marked words. A word with k odd steps preserves this group operation, after translating its output origin, exactly through modulus 3^(k+1). At its first failing digit, there is a canonical repair and the uncorrected word already agrees on exactly **two thirds** of the inputs. At higher precision the agreement splits around three arithmetic roots, two of which lie above 1.

## Exact group-affine threshold

On the inverse table the coordinate y represents the principal unit 1+3y. It carries y⊙z=y+z+3yz, and y=1 generates each finite level because its unit is 4. On a cyclic elliptic model this is ordinary elliptic addition after relabeling the residues by their exponents of 4.

A prescribed finite forward word, with k≥1 odd moves and A divisions by two, gives the affine 3-adic map x↦b+u x where u=3^k 2^(−A) and b is its retained carry. Translate its output by the group inverse of b. The resulting map is ordinary scalar multiplication F_a(x)=a x in the residue labels, where a=u/(1+3b), so v₃(a)=k. Directly,
```text
F_a(x⊙y) − F_a(x)⊙F_a(y) = 3a(1−a)xy.
```
The valuation is exactly k+1 at x=y=1. This proves the threshold, independent of the carry or how the odd moves are spaced. In particular one odd move breaks at 27 and three odd moves first break at 243. It is a threshold for the **group operation**, not for the number of output residues.

## The unique true group map fixing the generator image

There is one continuous endomorphism H_a of the inverse table taking the generator 1 to a. It is obtained by power on principal units:
```text
ell = log(1+3a)/log 4,
H_a(y) = ((1+3y)^ell−1)/3.
```
Thus it can be executed on the cyclic elliptic clock by scalar multiplication by ell in the marked group coordinates. Let w be the leading unit of ell (equivalently of a). The restricted integral power series B(y)=(H_a(y)−a y)/3^(k+1) has reduction
```text
B(y) ≡ w(y+y²+y³) = w y(y−1)² (mod 3).
```
Indeed the y² and y³ coefficients each reduce to w by their binomial formulas. For every j≥4 the coefficient 3^(j−1) binom(ell,j) has valuation at least k+j−1−v₃(j)≥k+3; use binom(ell,j)=(ell/j)binom(ell−1,j−1). The linear coefficient is forced by H_a(1)=a. This is a polynomial reduction, not just an equality of three values: the double root at 1 is essential.

The series vanishes exactly at y=0 and y=1 among those two named points, so it factors as y(y−1)J(y) with J a restricted integral series reducing to w(y−1). Hensel gives a unique root β≡1 mod 3 of J, and J(y)/(y−β) is everywhere a unit, being a restricted series with constant nonzero reduction. The divisions are legitimate for restricted series: subtract the value at the root termwise, use the polynomial difference quotient, and the coefficients still tend to zero. Hence the exact agreement valuation for every y is
```text
v₃(H_a(y)−F_a(y)) = k+1 + v₃(y) + v₃(y−1) + v₃(y−β).
```
The usual infinite-val convention covers exact roots. The last two roots can coalesce.

## Counts, and how the delay controls the root cluster

Set h=r−k−1 and s=v₃(β−1). If h≤0 the maps agree on the whole clock mod 3^r. Otherwise the agreeing fraction is
```text
3^(−h) + 3^(−ceil(h/2))    if h ≤ 2s,
3^(−h) + 2·3^(−(h−s))     if h > 2s.
```
The first term is the ball at zero. At the cluster over 1 the two distances are identical until reaching separation s; past the split they contribute two disjoint balls. No input over 2 passes even the first new digit. At modulus 27 for one odd step there are 18 agreeing inputs regardless of the delay.

The separation is exact from the derivative:
```text
s = v₃(ell(1+3a)/4−a) − k−1.
```
For k≥2 this is always 1. To see it, the linear term in a of the numerator is a(3/(4log 4)−1), with coefficient valuation 2 (log 4/3≡5/2 mod 27). The quadratic term has coefficient valuation 1 and higher terms are deeper, so the linear term wins for k≥2.

For k=1 write a=3z. The numerator divided by 27z is a restricted integral series G(z)≡−1+2z mod 3, from the quadratic term in (1+t)log(1+t). It has a unique root z_*≡2 mod 3, and G(z)/(z−z_*) is a unit. Thus s=1+v₃(z−z_*). For a **single** odd step with e halvings, z=1/(2^e+3). If e is even, s=1. If e=1+2j is odd, j↦1/(2·4^j+3) parametrizes the entire z≡2 mod 3 ball, and differences have valuation 1+v₃(j−j'). There is one j_* in Z₃ with z(j_*)=z_*, and
```text
s = 2+v₃(j−j_*)   (odd halving delay e=1+2j).
```
For example e=1 has s=2, e=2 has s=1, and e=5 has s=3. These describe agreement with the generator-normalized inverse group map. The valuations do not select legal branches for integers or constrain their stopping times.

## Replay

Node.js checks 198,198 finite input/slope cases, using an exact inverse-delay table instead of logarithmic floating-point approximations, and gives examples through modulus 3⁸.
```js

const v=x=>{if(!x)return Infinity;let k=0;while(x%3===0){x/=3;k++;}return k;};
function setup(m){const Q=3**m,J=[],L=[];let x=0;for(let j=0;j<Q;j++){J.push(x);L[x]=j;x=(4*x+1)%Q}return {Q,J,L};}
const expected=(h,s)=>h<=0?1:3**(-h)+(h<=2*s?3**(-Math.ceil(h/2)):2*3**(-(h-s)));
let comparisons=0;
for(let m=2;m<=6;m++){
 const {Q,J,L}=setup(m);
 for(let a=3;a<Q;a+=3){
  let k=v(a), h=m-k-1, yes=0;
  for(let y=0;y<Q;y++){
   const E=J[L[a]*L[y]%Q]-a*y;
   if(E%Q===0)yes++; comparisons++;
   if(h===1&&((E%Q===0)!==(y%3!==2)))throw Error("first bad digit");
  }
  if(h<=0||k>=2||a%9===3||h<=4){
   const s=k>=2||a%9===3?1:2;
   if(yes!==Math.round(Q*expected(h,s)))throw Error("agreement count");
  }
 }
}
const inv=(x,q)=>{for(let i=1;i<q;i++)if(x*i%q===1)return i;throw Error("not unit");};
const examples=[];
for(let e of [1,2,3,4,5])for(let m=3;m<=8;m++){
 const {Q,J,L}=setup(m), b=inv(2**e,Q), a=(3*b*inv(1+3*b,Q))%Q;
 let yes=0;for(let y=0;y<Q;y++)if((J[L[a]*L[y]%Q]-a*y)%Q===0)yes++;
 examples.push([e,m,yes]);
}
if(comparisons!==198198||examples.find(x=>x[0]===1&&x[1]===7)[2]!==171||examples.find(x=>x[0]===2&&x[1]===7)[2]!==63||examples.find(x=>x[0]===5&&x[1]===7)[2]!==90)throw Error("root-depth examples");
console.log(comparisons,examples);
```
