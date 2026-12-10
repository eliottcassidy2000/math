# One primitive row per depth and two side probes determine the full coupled law

This continues the [coupled scalar weight decoder](https://github.com/eliottcassidy2000/math/commit/e98bed2a8c91c188b744a87d6e31e66e1c44e713), the [antipodal criterion](https://github.com/eliottcassidy2000/math/commit/0fa5461f76ebaf820b36143555839eeae79e2cd0), and [the six-weight minimum collision](https://github.com/eliottcassidy2000/math/commit/7a7ad7a6c6ccbabb67f33a06e14270e6bcbab7c7). The point here is not to reconstruct a list when the finite law cannot distinguish it, but to reconstruct the **entire finite law** using only linearly many coefficients, for any multiplicities and any finite residue set.

Let S_i be independent copies of X²+YZ, with independent Haar X,Y,Z in Z₂, and W=∑w_i S_i, U=∑S_i with integer weights. Let C_j(a,b) be the joint Fourier coefficient at (a,b) modulo 2^j. Given the number n of weights, the following observations determine the law at modulus 2^J:

* one primitive row C_j(1,b) at each level j≤J;
* the two exceptional entries C_2(2,1) and C_3(2,1), included if that level is visible.

If n is not known, read C_2(0,1) as well (when J≥2); its squared magnitude is 2^(-5n). At level one the pure U coefficient is 0 for n>0 and 1 for n=0, so a binary nonemptiness flag suffices. The total number of probed coefficients is at most 2^(J+1)+1, versus 2^(2J) in the full table. The two side entries are genuinely independent of the current primitive row and the entire preceding law, at their respective depths.

## Recursive reconstruction

For an odd a, the row is already given by cyclotomic Galois conjugation: C_j(a,b)=σ_a C_j(1,a^(-1)b). If a and b are even, both divide by two and the coefficient belongs to the preceding law. For pure U frequencies (a=0) use n. The only remaining case has s=v₂(b)<t=v₂(a)<j. Set l=j-s≥2, d=t-s≥1, B=b/2^s odd and A=a/2^t odd. Every scalar factor then has the same conductor 2^l and magnitude.

For a primitive odd frequency z at conductor 2^l, the scalar phase in eighth roots of unity is z mod 8 for odd l, and χ₄(z) for even l, where χ₄(z)=1 on z≡1 mod 4 and -1 on z≡3 mod 4. The YZ factor is positive real, and these are the usual quadratic Gauss phases (also obtained by the two-step binary recursion). Therefore the total phase exponent in the remaining case is

    odd l:  nB + 2^d A sum_i w_i               (mod 8)
    even l with d=1:  χ₄(B)(n−2 count_odd(w))  (mod 8)
    even l with d≥2:  χ₄(B)n                 (mod 8).

Only the sum of weights mod 4 and the count of odd weights mod 4 are needed. The exceptional conductor-4 probe (2,1) recovers the latter because its phase exponent is n−2 count_odd(w); the conductor-8 probe (2,1) recovers the former because its phase exponent is n+2 sum w. At level 2 the parity count is new; at level 3 the sum is new. At level j≥4 both probes are already present in the preceding law. This proves the claimed reduction, including joint laws that alias at any finite depth.

## Why both low-depth exceptions are real

At mod 4, the lists (0,0,1,2,3) and (0,1,1,2,3) have identical primitive rows (all entries vanish) and the same reduced law mod 2. Their odd counts differ by one, changing only the needed phase read.

At mod 8, the lists (0,0,1,2,3,4,5,5,6) and (0,1,1,2,2,3,4,5,6) agree on the primitive row and the full mod-4 law. Each has four odd weights and nine weights total. Their weight sums are 26 and 24, so C_3(2,1) differs by a sign. Unlike a pair transfer with fixed reduced multiplicities, this example shows why knowing equality of the reduced *law* does not in itself settle the new conductor.

## Exact phase replay

~~~js
function ph(J,t){
 const M=2**J; t=(t%M+M)%M;
 if(!t)return [0,0];let j=J;while(t%2===0){j--;t/=2;}
 if(j===1)return null;
 return [1-3*j,j%2?t%8:(t%4===1?1:7)];
}
function coeff(xs,J,a,b){
 let ell=0,p=0;for(const w of xs){let z=ph(J,a*w+b);if(!z)return 'zero';ell+=z[0];p+=z[1];}
 return ell+':'+p%8;
}
function record(xs,J){
 let out=[];
 for(let a=0;a<2**J;a++)for(let b=0;b<2**J;b++)out.push(coeff(xs,J,a,b));
 return out.join(',');
}
function primitive(xs,J){return Array.from({length:2**J},(_,b)=>coeff(xs,J,1,b)).join(',');}
for(const [J,x,y] of [
 [2,[0,0,1,2,3],[0,1,1,2,3]],
 [3,[0,0,1,2,3,4,5,5,6],[0,1,1,2,2,3,4,5,6]],
]){
 if(x.length!==y.length || primitive(x,J)!==primitive(y,J) || record(x,J-1)!==record(y,J-1))throw Error('alias');
 if(coeff(x,J,2,1)===coeff(y,J,2,1))throw Error('marker');
}
~~~
