# Marked odd-table Frobenius compression: degree s+1 first-seam determinant, exact rare-seam constants

22 Dec 2026. Extends [Weil's mod-nine marked first-hit and perpetuity](https://github.com/eliottcassidy2000/math/commit/cc65e64d9b36dc9bdd11b39bbf3b34d061cbdbbc) to every ternary depth using the old [THM-4822 nilpotent Syracuse finite section](https://github.com/eliottcassidy2000/math/commit/cac59265c57e388aaf6fc103eda0b63944af369a). All probability statements concern exact finite exponent cylinders and their iterated natural-density limit; no iid claim for individual integer orbits.

## 1. A finite-memory identity and its rank-one defect

At depth s>=1 take U_s=(Z/3^s)^×. Weight an odd accelerated step x -> (3x+1)2^-k, k>=1, by 2^-k(3/2^k)^theta. Write M_theta for its transfer matrix, q=3^theta/(2^(1+theta)-1), and P=M_theta/q. Because every step multiplies the input coefficient by 3 and a unit, every word of s letters maps all initial addresses to the same final residue. Thus P^s=1 pi for a strictly positive stationary row pi; indeed all transitions of P are positive since 2 generates U_s. It follows that M_theta has eigenvalues q and 0 only, with characteristic determinant det(I-zM)=1-qz. (The unweighted version is already in THM-4822.)

Mark one set of exponents on a named transition from r to b, with total tilted weight w. Delete their contribution: K=M-w e_r e_b^T. Put R_s(z)=sum_{j=0}^{s-1} z^j M^j. The resolvent is
(I-zM)^-1 = R_s(z)+(qz)^s 1 pi/(1-qz).
The rank-one determinant lemma gives the exact theorem
**det(I-zK)=(1-qz)(1+zw sum_{j=0}^{s-1} z^j(M^j)_{b,r})+zw(qz)^s pi(r).**
Degree at most s+1, although the original table has 2*3^(s-1) rows. This prices a physical marked seam without using a full table determinant. It also determines every nonzero eigenvalue of K by reciprocal roots. If K is nonnegative primitive (as in the self-loop seam below), its Perron root is the reciprocal of the least positive zero. No scalar determinant-sign criterion beyond this is being assumed.

More generally delete d independent marked edges (or any defect of rank <=d) written UV^T. Set D=I_d+zV^T R_s(z)U. Then
det(I-zK)=(1-qz)det D + z(qz)^s pi U adj(D)V^T 1.
Degree <=ds+1. Proof: matrix determinant lemma followed by the rank-one update of D; the expression is polynomial even if D is singular. Spectral memory grows with the number of marked seams TIMES the ternary depth, not the total number of residues. This is a finite determinant analogue of preserving only the overlap defect; it is not a construction of absolute shtuka.

## 2. Every odd-table seam r_s=1/4 mod 3^s

Use the user's odd table mark 3^s | (4n-1): r_s=4^-1. A self-return has 2^k=7 mod3^s. Let L=2*3^(s-1) and choose the unique e_s in [1,L] with 2^e_s=7. It is even, so every marked exponent k=e_s mod L is >=2 and this step contracts every positive n>1 (independently of the full interval from previous seam). Its weight is w_theta=3^theta*2^(-(1+theta)e_s)/(1-2^(-(1+theta)L)).

At theta=0 and 1, q=1. Denote stationary rows pi_0, pi_1 and marked frequencies f_i=w_i pi_i(r_s). Then the waiting-time expectation from r_s to the next seam is precisely 1/f_i under the corresponding exponent law. Regeneration at the same r_s after each seam yields the reciprocal frequency, by the renewal reward theorem (finite mean also follows from a uniformly positive chance of visiting r_s and then taking the seam in two steps). Tilting the entire one-seam path by its multiplier A weights each exponent by 3*4^-k, normalized; this tilted probability law is absorbed a.s., so E[A]=1.
E[log A]= (log3-2log2)/f_0 <0,
E[A log A]=(log3-(4/3)log2)/f_1,
E[C]=1/(3f_0).
The first two identities are Wald on the geometric exponent tape. For the last, write C=(1/3)sum_{j=1}^tau product_{i=j}^tau a_i, a_i=3/2^k. Conditional on the past up to j-1 when tau>=j, the remaining product to the first seam has expectation 1 by absorption under theta=1, for every current residue. Then Tonelli gives E C.

Since the killed matrix at theta=1 has rho<1, the moments extend to some theta>1 by continuity. The repeated iid real-affine seam blocks thus have the Goldie index-one stationary tail (same theorem and conditions as Weil's proof):
Pr(Z>X) ~ **f_1/[3 f_0 (log3-(4/3)log2)] / X**.
Nonarithmetic follows from the two direct exit words with k=e_s and e_s+L and a three-step exit via another state (all transitions are positive); their log differences include Llog2 and 2log3 minus an integer log2. The direct words have distinct affine fixed points. E log A<0, E C finite, E A=1, E A log A finite, and positivity hold as above. This is a family of cylinder-model stationary distributions, not an integer Collatz orbit theorem.

## 3. Exact examples and a non-monotone spectral warning

s=1,2,3,4,5,6 have r_s=1,7,7,61,61,547 and e_s=2,4,16,16,70,394. At s=1,2,3 the ordinary f_0 and tilted f_1 respectively are:
- 1/9 and 1/25,
- 8/3969 and 64/1863225 (Weil's exact mod-nine calculation),
- 1376/9816993207 and 204719104/524707386970245140025.
The tail numerator relative to the unmarked ordinary random step model, i.e. f_1/f_0, is respectively 9/25, 72/4225, 57577248/20684720308525. Absolute tail constants ~0.6880100853, 0.03256852475, 0.00000531977855. The mean wait at depth three is 7134442.7376... odd steps. Cheap residue certification alone is not a cheap physical wait.

At theta=0 the first three marked determinants are
s1: 1-2z/3-2z^2/9,
s2: 1-59z/63-236z^2/3969-8z^3/3969,
s3: 1-262139z/262143-1048556z^2/68718952449+18736z^3/68718952449-160z^4/1205595657.
**At depth three the z^3 coefficient becomes positive.** In particular the mod-nine all-negative lower-coefficient argument does not transport mechanically. The full rank-one renewal polynomial is the correct object at all depths; Perron/root ordering or an independent enclosure is needed.

## 4. Exact replay with circular multiplication tables

For the ordinary or theta=1 tilted law use B=2,4 and e in 1..L. Exponent weights are (B-1)B^(L-e)/(B^L-1). Map each input residue to 3x+1, gather in powers-of-two columns, then apply cyclic geometric convolution. If A_i is the raw mass at column i and N_j the output numerator, N_(j+1)=B N_j-(B-1)(B^L-1)A_(j+1). One sweep computes an entire step; no dense matrix. The following records r-return probabilities through s, stationary frequencies, and determinant coefficients exactly.
```js
function gcd(a,b){while(b)[a,b]=[b,a%b];return a<0n?-a:a}
function F(n,d){let g=gcd(n,d);return [n/g,d/g]}
function add([a,b],[c,d]){return F(a*d+c*b,b*d)}
function mul([a,b],[c,d]){return F(a*c,b*d)}
function neg([a,b]){return [-a,b]}
for(let s=1;s<=4;s++)for(let B of [2n,4n]){
 let m=3**s,L=2*m/3,iy=Array(m).fill(-1),ys=[],y=1;
 for(let i=0;i<L;i++){iy[y]=i;ys.push(y);y=2*y%m;}
 let r=ys.find(x=>4*x%m===1),e=iy[7%m]||L,Q=B**BigInt(L)-1n,c=B-1n;
 let weights=Array.from({length:L},(_,i)=>c*B**BigInt(L-(i||L)));
 let row=Array(m).fill(0n);row[r]=1n;let d=1n,ret=[];
 for(let n=0;n<=s;n++){
  ret.push(F(row[r],d));
  let a=Array(L).fill(0n);for(let x of ys)a[iy[(3*x+1)%m]]+=row[x];
  let nw=Array(m).fill(0n),v=0n;
  for(let i=0;i<L;i++)v+=a[i]*weights[i];
  for(let j=0;j<L;j++){nw[ys[j]]=v;v=B*v-c*Q*a[(j+1)%L];}
  if(nw.reduce((a,b)=>a+b,0n)!==d*Q)throw Error("mass");
  row=nw;d*=Q;
 }
 let w=F(weights[e%L],Q),poly=Array.from({length:s+2},()=>[0n,1n]);poly[0]=[1n,1n];poly[1]=[-1n,1n];
 for(let j=0;j<s;j++){let v=mul(w,ret[j]);poly[j+1]=add(poly[j+1],v);poly[j+2]=add(poly[j+2],neg(v));}
 poly[s+1]=add(poly[s+1],mul(w,ret[s]));
 console.log(s,B.toString(),r,e,mul(w,ret[s]).map(String),poly.map(x=>x.map(String)));
}
```

## Archive connections
- [October nilpotent transfer sections THM-4821/4822](https://github.com/eliottcassidy2000/math/commit/cac59265c57e388aaf6fc103eda0b63944af369a): exact erasure under s-step common exponent tape, now used to compress a killed spectral section.
- [Ternary mark's first three return lengths](https://github.com/eliottcassidy2000/math/commit/edd4760a8dfee654e3513bdedfdce109d2130216): distinguished local returns can ascend; our self-loop exponent seam is a different, explicitly contracting mark.
- [Wild-break support and Schur census](https://github.com/eliottcassidy2000/math/commit/5edfbefcd30a34b74f2801ce4086b352956c963b): replace a huge matrix determinant with the small marked interaction block without forgetting the marked ports; the rank-one pole is the extra common direction.
