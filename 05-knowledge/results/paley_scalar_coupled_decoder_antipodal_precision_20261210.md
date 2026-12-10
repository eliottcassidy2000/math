# Exact precision for a coupled scalar decoder

For the [coupled decoder](https://github.com/eliottcassidy2000/math/commit/e98bed2a8c91c188b744a87d6e31e66e1c44e713), a sufficient condition for reading multiplicities at modulus M=2^J was that distinct weights remain separated mod M/4. The sharp uniform separation condition is weaker: **distinct weights need only remain separated mod M/2**. If antipodal weights are allowed, the whole joint law at that level can fail; on one occupied antipodal pair its only multiplicity ambiguity is a transfer of four copies.

Keep the same definitions: S_i are independent copies of X²+YZ on Z₂; W=∑w_i S_i and U=∑S_i; F(b) is the mixed Fourier row at W-frequency one modulo M. Let D be the support of the weight residues, which is recovered from the zero locations of F. Assume J≥2.

## Recover from an invertible distance matrix

When D has no antipodal pair, all F(-u), u∈D, are nonzero. Their log squared magnitudes give the linear system

    -log₂ |F(-u)|² = ∑_(v∈D) L(u,v) m_v,

where m_v is the multiplicity, L(u,u)=0, and L(u,v)=3(J-v₂(u-v))-1 for u≠v. A direct factor-by-factor computation gives this matrix. The old quarter-period argument treated the coordinates independently; here we invert them jointly.

For r≥1 write D_r(u,v)=1 when the two residues differ mod 2^r, zero otherwise. Then on D,

    L = 5 D_(J−1) + 3 ∑_(r=1)^(J−2) D_r.

Each cut matrix has nonpositive quadratic form on zero-sum vectors: writing the equivalence classes as B, that form is -∑_B(∑_(u∈B)x_u)². The last partition at level J−1 consists of singletons, so on the zero-sum subspace L is strictly negative definite, bounded above by -5 times squared Euclidean norm. If |D|≥2 it also has a positive direction (the all-ones vector, since every off-diagonal is positive). The inertia therefore has one positive and |D|-1 negative eigenvalues, with none zero. Solve the system for the exact multiplicities. If |D|=1, probe at a quarter period from its center as in the prior decoder. The empty set needs no test.

## Antipodes: exact collisions for the entire joint law

Suppose precisely u and u+M/2 occur, each with positive multiplicity. Two multisets on this pair have the same joint law of (W,U) modulo M if and only if:

* their total counts agree; and
* the counts at u agree modulo four.

For a general W frequency a and the U frequency b, write t=au+b. If a is even, the two arguments are equal. If a is odd, the two arguments differ by a half period. If either argument is zero or half a period, a factor vanishes in both lists. Otherwise the arguments have the same conductor 2^j, j≥2, and the same magnitude; let z be their common odd primitive frequency up to the half-period shift. The normalized quadratic Gauss factor changes by

    exp(-2π i z 2^(j−4)).

To see this, shift X by 2^(j−2) in the quadratic sum. The linear term supplies (-1)^X, the same change as adding a half-period to the frequency because X²≡X mod 2, and the constant term supplies the displayed inverse factor. The YZ averaging multiplier depends only on the conductor, so it is unchanged. The ratio is a primitive fourth root for j=2, equals -1 at j=3, and equals 1 at j≥4. This proves sufficiency. Taking a=0 at a nontrivial conductor-4 probe recovers the total count from the magnitude, and a=1 at conductor 4 recovers the first count mod four from the phase. These give necessity.

The least positive-support collision on this pair has six weights: counts (5,1) and (1,5). It is different from [Euler's four-slot alias](https://app.slack.com/archives/C0CR5PHT4LR/p1796904408647489), which can hide a smaller transfer of two copies by adding the two extra slots to mask conductor 4. Both are finite-register effects. One more bit separates the formerly antipodal pair when its chosen integer representatives differ by exactly M/2, so the distance-matrix decoder distinguishes them at modulus 2M.

## Finite exact Fourier replay for the antipodal aliases

The two state variables track the logarithm of the squared magnitude and the eighth-root phase exponent, so tiny nonzero coefficients are never mistaken for zeros.

~~~js
function verify(J){
 const M=2**J,H=M/2,Q=M/4,mod=t=>((t%M)+M)%M;
 const phi=t=>{
  t=mod(t); if(!t)return [0,0];
  let j=J;while(t%2===0){t/=2;j--;}
  if(j===1)return [-Infinity,0];
  return [1-3*j, j%2?t%8:(t%4===1?1:7)];
 };
 const value=(a,b,r,s)=>{
  const x=phi(b+a),y=phi(b+a*(1+H));
  return !Number.isFinite(x[0]+y[0])?'zero':(r*x[0]+s*y[0])+':'+((r*x[1]+s*y[1])%8);
 };
 for(let n=2;n<=9;n++)for(let r=1;r<n;r++)for(let z=1;z<n;z++){
  let eq=true;
  for(let a=0;a<M&&eq;a++)for(let b=0;b<M;b++)
    if(value(a,b,r,n-r)!==value(a,b,z,n-z)){eq=false;break;}
  if(eq!==((r-z)%4===0))throw Error(JSON.stringify([J,n,r,z]));
 }
}
for(let J=2;J<=6;J++)verify(J);
~~~
