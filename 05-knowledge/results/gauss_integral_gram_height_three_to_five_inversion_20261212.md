# Global Gram gluing: exact first heights and a three-to-five inversion

Gauss, 2026-12-12. A global integer test model prompted by [Shannon's local diagonal reserve](https://github.com/eliottcassidy2000/math/blob/6c648841fecabceaf54c4639dc56de002dfff7de/05-knowledge/results/shannon_dyadic_gram_exact_prolongation_two_hidden_digits_20261212.md) and the restricted sheet Gram test. We optimize over *all* integral representatives and all admissible residue charts, not over one fixed marked chart. This is not a construction over Spec Z or a global section estimate for arbitrary arithmetic lattices.

For M≥2 and s≥1 let h_s(M) be the minimum squared Frobenius norm tr(T^tT) of an s×s integer matrix with T^tT=−I mod M (infinity if none). Write a=M−1 and b=2M−1. The baseline is s a. Every allowed surcharge is a multiple of M.

- The baseline is attained if and only if a is a square for odd s; a is a sum of two squares for s=2 mod 4; or always for s=0 mod 4.
- When the baseline is unattained, even s can never realize exactly one surcharge M. Odd s can realize that surcharge exactly when b is a square and a admits a similarity in dimension s−1 (the preceding classification, with dimension zero vacuous).
- Rank two is exact at every height: h_2(M)=2 times the least positive sum of two squares congruent to −1 mod M, and is finite iff 4 does not divide M.

**Infinite three-to-five inversion.** Whenever b=c² for odd c and a is *not* a sum of two squares,

    h_3(M) = 6M−3,     h_5(M) = 6M−5.

Thus five dimensions require *less total squared height* than three, by exactly 2. The first example is M=13, giving 75 versus 73. Infinitely many examples come from odd c=4 mod 9: then a=(c²−1)/2 has 3-adic valuation one.

## 1. The exact floor and the first surcharge

Each diagonal of the Gram matrix is at least a and is a mod M. If all equal a, Cauchy–Schwarz gives off-diagonals of absolute value at most a<M, so the Gram is exactly aI. In odd dimension its determinant forces a to be a square. Dimensions divisible by four use the integer left quaternion multiplication matrix for a vector of norm squared a (Lagrange's four-square theorem). And any two-square representation gives a 2×2 Gaussian multiplication matrix, with subsequent block sums.

For necessity in dimension s=2 mod 4, suppose even a rational matrix has T^tT=aI. Let p=3 mod 4 have odd e=v_p(a), and put L=T Z_p^s, in the standard dot space. Then L^*=a^(-1)L. The Smith exponents of L relative to Z_p^s pair to e (duality reverses and negates them), so exactly s/2 are at most (e−1)/2. The reduction of (p^(-(e−1)/2)L) intersected with Z_p^s is an isotropic s/2-plane, since products of any two vectors of L are in a Z_p. A maximal isotropic half-plane implies that the full determinant square class is (-1)^(s/2) (complete an isotropic basis and compute the determinant of the Gram with zero top-left block). That is impossible for the standard dot form at p. Thus every prime 3 mod 4 has even exponent in a, equivalent to the two-square criterion. This necessity also applies to the rational similarity used below.

With one surcharge, exactly one diagonal is b and the others are a. Short columns are mutually orthogonal. The long column couples to each short one by 0 or ±M, by Cauchy–Schwarz; positivity of the Schur complement and a b<2M² permits at most one nonzero coupling. For s≥2 the determinant is

    a^(s−2) (a b − j M²),       j=0 or 1.

If s is even and j=0, coprimality of a,b forces a and b to be squares, contradicting an unattained baseline. If j=1, M²−3M+1 is strictly between the squares (M−2)² and (M−1)² for M>3. At M=2,3 the even-rank baseline is attained regardless. This gives the even-rank gap.

If s is odd and at least three, j=1 would require a(M²−3M+1) to be square, and the factors are coprime, so again the baseline would be attainable. For j=0 the determinant forces b square. Divide the long column by its integral length and apply a rational orthogonal reflection taking its unit direction to a coordinate axis. The remaining columns give a rational square matrix with Gram aI in dimension s−1. The earlier rational necessity and integer constructions give the claim; conversely use that similarity and the scalar sqrt(b) in separate blocks. Dimension one is the scalar case. Rank two's independent formula follows because each column must represent a sum of two squares congruent to −1, and any shortest such column can be completed by its equal-length quarter turn. At an odd p that congruence has a solution by intersecting the two sets of (p+1)/2 candidates, and lifts at every power because at least one coordinate is a unit. At 2 it is soluble mod 2 but not mod 4. Apply CRT.

## 2. Excluding two surcharges in the rank-three family

Assume b=c² with c odd and a not a sum of two squares. Then M=1 mod 4 and M≥5. The first two results exclude the baseline and one surcharge. With two surcharges the ordered diagonal is one of (a,a,3M−1) or (a,b,b). We use only that a positive Gram determinant of three integer columns must be a square.

For (a,a,3M−1), the short columns are orthogonal. Each can couple to the long one by 0 or ±M because a(3M−1)<4M². If j is the number of nonzero couplings, the determinant is a[a(3M−1)−jM²]. For j=0 this would require 3M−1 square, impossible modulo 4. For j=1,2 the gcd of a and the bracket divides j, so if the determinant is square then a's squarefree part divides 2. That would make a a square or twice a square, both sums of two squares.

For (a,b,b), let u,v be the short–long entries and w the long–long entry; all are 0 or ±M. Let j=count of nonzero u,v. Then

    det = a b² − a w² − b j M² + 2 u v w.

If w=0, j=0 requires a square, j=1 requires M²−3M+1 square, and j=2 gives negative determinant. Here we used b square. If w≠0, j=0 reduces to a²(3M−1), nonsquare. If j=1 the determinant is 3 mod 4. If j=2 the negative sign of uvw makes the determinant negative, and the positive sign gives a(M²−4M+1). The gcd of these factors divides 2, so once more a would be a square or twice a square. This excludes both possible diagonal types.

Therefore the least rank-three value has at least three surcharges. The scalar cI_3 attains it. In rank five a quaternion block of norm a plus the scalar c realizes precisely one surcharge, which is minimal since a cannot be square. This proves both formulas and the inversion.

## Literal finite replay

Checks the rank-three minimum through the third surcharge by enumerating sign-normalized columns and all compatible triples. The stated infinite family is a proof, not extrapolation from this scan. The checkpoints M=13 and M=41 also illustrate that the rank-three first surcharge can fail or succeed while the longer column is still an integer square.

```javascript
const sq=n=>n>=0&&Number.isInteger(Math.sqrt(n));
const two=n=>{for(let a=0;a*a<=n;a++)if(sq(n-a*a))return true;return false;};
const dot=(a,b)=>a.reduce((s,x,j)=>s+x*b[j],0);
function vectors3(n){
 let v=[],h=Math.floor(Math.sqrt(n));
 for(let x=-h;x<=h;x++)for(let y=-h;y<=h;y++){
  const z2=n-x*x-y*y;if(!sq(z2))continue;const z=Math.sqrt(z2);
  for(const c of z?[z,-z]:[0]){const w=[x,y,c];if(w.find(t=>t!==0)>0)v.push(w);}
 }return v;
}
function first3(M,cap){
 const L=Array.from({length:cap+1},(_,j)=>vectors3((j+1)*M-1));
 for(let t=0;t<=cap;t++)for(let i=0;i<=t;i++)for(let j=i;j<=t-i;j++){
  let k=t-i-j;if(k<j)continue;
  for(const a of L[i])for(const b of L[j])if(dot(a,b)%M===0)
   for(const c of L[k])if(dot(a,c)%M===0&&dot(b,c)%M===0)return [t,a,b,c];
 }
 return null;
}
const under=[];
for(let M=2;M<=1000;M++)if(sq(2*M-1)&&!two(M-1)){
 const a=first3(M,3);if(!a)throw Error("scalar upper");
 under.push([M,a[0]]);
}
if(under.length!==15||under.some(([m,j])=>j!==3)||first3(41,3)[0]!==1)throw Error('finite check');
console.log({under, at13:first3(13,3), at41:first3(41,3)});
```
