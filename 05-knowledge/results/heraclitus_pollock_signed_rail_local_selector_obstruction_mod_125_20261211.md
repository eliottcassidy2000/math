# A mod-125 obstruction to making the fixed-coefficient Pollock rail pointwise

2026-12-11. **PROVED for the specific fixed-coefficient rail**, not for all five-tetrahedron constructions. Continue [Cauchy's signed off-square family](https://github.com/eliottcassidy2000/math/commit/7379de1bae9175258fc9dc8cfa6771bbd9bacb12), whose count is across centers and whose next question is whether its inverse can force a mixed target at a prescribed center.

Keep k=7071170305=5·4549·310889. The two exact outputs of this rail are
```
D=40h²+25h+5+knj,
m=n²+j²+(k²−20)h²−16h−4−knj.
```
The sign and real-size constraints are not needed for the following local obstructions. In particular passing the local tests does not by itself give a witness in the real radius and height boxes.

## Exact image at 5

For m,D in Z_5 there exists a 5-adic triple (n,j,h) producing them iff:
* If m is not 1 mod 5, then 5 divides D.
* If m=1 mod 5, then either D mod 25 is 10, 15 or 20, or D=5 mod 125.

Indeed 5 divides D and κ=k/5 is 1 mod 5. Modulo 5 the map to (m,D/5) reads
```
m = n²+j²−h−4,
D/5 = 8h²+1+nj.
```
The replay exhausts all 125 residue triples. All attained residue pairs have a two-by-two nonzero Jacobian minor except (m,D/5)=(1,1), whose **only** residue preimage is n=j=h=0. The pair (1,0) has no preimage. Every regular pair therefore has every 5-adic lift by Hensel.

In the singular pair write n=5x,j=5y,h=5z. It is then necessary that D/5=1 mod 25. Set V=(D/5−1)/25 and M=(m+4)/5. The exact reduced outputs are
```
V=8z²+z+κxy,
M=5(x²+y²)+5(k²−20)z²−16z−5kxy.
```
Take x=1. Modulo 5 the second equation uniquely determines z, then the first uniquely determines y, and the two derivatives form an invertible triangular matrix. Thus every pair in that narrower class lifts. This proves the exact mod-125 gate, not just a failed residue search.

## The other two coefficient primes

At p=4549 or 310889, D must lie in the quadratic image of 40h²+25h+5, which has (p+1)/2 values mod p. For all noncritical values every  p-adic m is possible and every lift of D is possible: both p are 1 mod 4, so every residue of n²+j² has a representation other than (0,0), including zero. Pair a nonzero n or j derivative in the m row with the nonzero h derivative in the D row and apply Hensel.

At the critical class D≡35/32 mod p put h_* = −5/16 and g(h)=(k²−20)h²−16h−4. Write R=m−g(h_*) mod p and U=(D−35/32)/(p(k/p)) mod p. Necessarily
```
R+2U and R−2U are both squares mod p.
```
This comes from n²+j²=R and nj=U, since the square in h−h_* only contributes from the next p-adic digit. If both squares are nonzero, their roots reconstruct n,j with n²−j²≠0. With h=h_* held fixed, the Jacobian of (m,(D−35/32)/p) in n,j has determinant 2(k/p)(n²−j²) mod p. Thus this regular part of the critical branch lifts every pair having the specified residues. The zero-square higher singular cases at these two primes are not classified here.

## Consequence for selection

The original CRT bank only prescribes classes modulo 24K and 192K, both coprime to k. Thus none of these new conditions is automatic in that bank. The upper density in the (m,D) grid from the exact 5-adic test and the other two primes' first digits alone is
```
(116/625) · (4550/(2·4549)) · (310890/(2·310889)) ≈ 0.04641.
```
Here Haar density at 5 is (4/5)(1/5)+(1/5)(3/25+1/125)=116/625. That product is an upper bound and does not use the additional critical-fiber obstructions. In particular the fixed-k rail cannot be a selector for every admissible (m,D), even with arbitrarily wide radii. It might still select some D at each prescribed m; the test does not settle that, and it says nothing about a representation obtained outside this rail. Varying the coefficient k rather than throwing more searches at this one rail is a different possible repair.

## Exact replay of the singular chart at 5

```js
const mod=(x,p=5)=>(x%p+p)%p;
const all=Array.from({length:5},()=>Array(5).fill(0));
const reg=Array.from({length:5},()=>Array(5).fill(0));
for(let n=0;n<5;n++)for(let j=0;j<5;j++)for(let h=0;h<5;h++){
 const m=mod(n*n+j*j-h-4),d=mod(8*h*h+1+n*j);
 all[m][d]++;
 const H=mod(16*h+5);
 if(mod(2*n*H+j)||mod(2*j*H+n)||mod(2*(n*n-j*j)))reg[m][d]++;
 else if(m===1&&d===1&&(n||j||h))throw Error("singular preimage");
}
for(let m=0;m<5;m++)for(let d=0;d<5;d++){
 if(m===1&&d<=1){if(reg[m][d]||all[m][d]!==d)throw Error([m,d,all[m][d]]);}
 else if(!reg[m][d])throw Error([m,d,"missing regular lift"]);
}
for(const p of [4549,310889]){
 let k=7071170305;
 if(k%p||mod(p,4)!==1||new Set(Array.from({length:p},(_,h)=>mod(40*h*h+25*h+5,p))).size!==(p+1)/2)throw Error(p);
}
```
