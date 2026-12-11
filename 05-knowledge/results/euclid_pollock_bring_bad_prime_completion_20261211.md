# Bad-prime completion of the reduced Pollock moment gate

This completes the local criterion for the system Σx_i=Σx_i³=0, Σx_i²=D from [the four good-characteristic gates](https://github.com/eliottcassidy2000/math/commit/31545b2b87d8210040264e140e53f42357c0b961). Here D is positive even for the Pollock application; the criterion concerns the reduced exact moments, not the unrestricted five tetrahedral summands.

**At 3.** Replace the cubic equation by e_3=0, where e_3 is the third elementary symmetric function, since p_3=3e_3 on p_1=0 over Z_3. If D≡0 mod 3, the number of nonzero slots mod 3 is either zero or three. In the latter case sum zero forces the three signs equal, giving e_3=±1, impossible. Thus every solution is divisible by 3 in every coordinate, and descent forces even v_3(D). Conversely for unit D mod 3 choose (a,−a,b,−b,0) with 2(a²+b²)=D mod 3 by taking one nonzero a for D=2 and two nonzero a,b for D=1. The three values −1,0,1 appear; the Jacobian rows for p_1,p_2,e_3 are 1,2x_i,e_2+x_i² on the zero-sum locus. The rank-three criterion gives the lift, and scaling covers even valuation.

**At 2.** Write U=D/2; odd D is impossible by p_1=0. Writing U=2^v u with u odd, the exact test is
```
v even:   u ≡ 1 mod 4;
v odd:    u ≡ 1, 5, or 7 mod 8.
```
Necessity needs only a tiny finite certificate followed by descent. Parametrize the five slots by a,b,c,d,e=−a−b−c−d. On this locus U=Σ_(i=1)^4 x_i²+Σ_(i<j≤4)x_i x_j is an integral polynomial, so its residue modulo 16 is well-defined on four slots mod 16. Check p_3=0 mod 16 and require at least one odd slot: the possible U residues are {1,2,5,9,10,13,14}. In particular a primitive solution never has U divisible by 4; each further factor 4 forces all coordinates even and can be divided out. Here is the exhaustive certificate (sorting the first four entries loses no cases):
```js
const dset=new Set();
for(let a=0;a<16;a++)for(let b=a;b<16;b++)
for(let c=b;c<16;c++)for(let d=c;d<16;d++){
 if(((a|b|c|d)&1)===0)continue;
 const e=-a-b-c-d;
 if((a**3+b**3+c**3+d**3+e**3)%16===0)
  dset.add(((a*a+b*b+c*c+d*d+e*e)/2)%16);
}
if([...dset].sort((a,b)=>a-b).join()!=="1,2,5,9,10,13,14")throw Error("gate");
```
For sufficiency, the symmetric tuple (a,−a,b,−b,0) realizes all U odd and 1 mod 4 (choose b=0 or 2 so U−b²≡1 mod 8) and all U≡2 mod 8 (choose b=1). The remaining primitive class U≡14 mod 16 comes from the integer tuple (1,5,9,−7,−8), whose U is 110. Every target U≡14 mod 16 has U/110 congruent to 1 mod 8 as a 2-adic unit, hence is attained by square scaling this tuple. Multiply all coordinates by a power of 2 for subsequent factors 4.

**Density effect.** Among even D, U is an unrestricted integer parameter. The 2-adic pass fraction is (2/3)(1/2)+(1/3)(3/4)=7/12. At each of 3,7,19,23,47 the pass fraction is p/(p+1). By the Chinese remainder theorem and truncating the valuation tails, the combined excluded fraction is 1−(7/12)Π p/(p+1)≈0.658742. Thus the exact reduced moments rule out about 65.9% of even defects in the asymmetric narrow-box bank. This is a local desert count after the exact physical reduction, not a lower bound on actual representations in the complement.
