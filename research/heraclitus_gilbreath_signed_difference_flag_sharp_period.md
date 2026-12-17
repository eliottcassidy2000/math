# Signed Gilbreath transfers preserve a difference flag

The [signed-window transfer](https://github.com/eliottcassidy2000/math/blob/928b0285371c64161662878641123ae2ffe147db/research/gilbreath-periodic-sign-transfer-odd-moduli-prime-run-cap.md) gets a finite-period cap P m^d from cycling on all d-residue seeds. At depth two, with exactly the same marks, **2Pm is always enough**, and Pm suffices in a specified subcase. At general depth a stronger, layered mark gives a linear-in-precision cap. Both statements are finite-window implications via extending the *marked equations* periodically; they do not assume a real tape or actual prime run extends periodically.

## Same marks, depth two
Use z_i=x_(i+1)−x_i. If s_i signs the first difference, and t_i the second, the signed top row is
`y_i=t_i(s_(i+1) z_(i+1)−s_i z_i)`.
Consequently the step on (x,z) is (x+z, ε_i z+q_i), with ε_i=s_i/s_(i+1) and q_i=t_i s_(i+1)y_i. The recorded *top* coefficient vector (c0,c1,c2) already determines ε_i=c0/c2 and q_i=y_i/c2. No intermediate phase needs to be retained. Compose P steps, writing the period map
`M(x,z)=(x+A z+B, ε z+C)`
over Z/m. If ε=−1 its square is (x+AC+2B,z); therefore M^(2m)=1. If ε=1 then
`M^n(x,z)=(x+nAz+nB+AC·binom(n,2), z+nC)`.
It follows that M^m=1 for odd m, and for even m exactly when AC is even; otherwise M^(2m)=1. These are universal return times, not necessarily the shortest for the observed seed.

Sharpness for residue tapes at P=1 is attained by actual integer absolute differences. For even m, use x_i=1+binom(i,2), whose constant positive second difference gives M(x,z)=(x+z,z+1). Returning z needs a multiple of m, and coordinate x rules out odd multiples. For any m≥2 choose positive x_0=1 and alternate z=m+1,−m. Then x_{i+2}=x_i+1, the second absolute difference is 1, the top coefficient vector is constant (−1,0,1), and z has distinct alternating residues. Thus its exact period is 2m, including at odd m when the sign reversal is present.

## All depths, periodic layers
Retain signs of comparisons at *each* layer 0,…,d−1, with common period P along with the output residue and source band marks (signs need only agree on the original domains). Let x_i^(j) be the j-th absolute-difference layer. Across one step the d state coordinates obey simultaneously
`x_(i+1)^(j)=x_i^(j)+s_(i,j)x_i^(j+1)`
using the known output at j=d−1. The homogeneous-coordinate matrix on (x^(0),…,x^(d−1),1) is upper unitriangular. Periodically extend the prescribed signs and outputs, taking any missing phases arbitrarily; uniqueness of the recurrence gives the observed states on their common domain. Over Z/p^k its P-step product has order dividing
`p^(k−1+ceil(log_p(d+1)))`.
Proof: modulo p, writing the product I+N, N^(d+1)=0 and one power p^a≥d+1 kills N by binomial expansion. A matrix equal to I mod p gains at least one digit each time it is raised to p, also at p=2. CRT multiplies the prime-power bounds for a modulus with several prime factors.

The bound is sharp already at P=1 for residue tapes x_i=1+binom(i,d), all comparison signs positive and depth-d output 1. The homogeneous matrix is I plus a single upper shift, and the marked initial state (1,0,…,0,1) detects all coefficients of that shift. Set a=ceil(log_p(d+1)) and H=p^(k−1+a). In the test of H/p, use shift length j=p^(a−1)≤d. The p-adic valuation of binom(H/p,j) is exactly k−1: the formula binom(p^u,j)=(p^u/j) binom(p^u−1,j−1) has the latter binomial a unit by reducing (1+t)^(p^u−1) modulo p. Thus the residue state's order is exactly H. This is not a witness with an injective fixed-width band or a prime tape.

If the source band and residue identify each gap, a state return with the common phase recovers an integer period on the original gap tape (for late offsets use the first offset layer, whose state update agrees through the end via the triangular overlap of the state seed and final signature window). Equivalently, use the resulting virtual gap residues and the same triangular difference formulas on every observed d-tuple. For actual prime gaps the existing primorial argument then has the smaller marked period coefficient. These are conditional caps: nothing here forces periodic layer marks or bounded tape noise.

## Replay

```js
function choose(n,r){
 let x=1n;for(let j=1;j<=r;j++)x=x*BigInt(n-j+1)/BigInt(j);return x
}
let states=0,witnesses=0;
for(let m=2;m<=15;m++)for(const ep of [-1,1])
for(let a=0;a<m;a++)for(let b=0;b<m;b++)for(let c=0;c<m;c++){
 for(let x=0;x<m;x++)for(let z=0;z<m;z++){
  let u=x,v=z,j=0; do {
   [u,v]=[(u+a*v+b)%m,(ep*v+c+m)%m]; ++j;
   if(j>2*m)throw Error([m,ep,a,b,c,x,z]);
  } while(u!==x||v!==z);
  const B=ep===1&&(m%2===1||a*c%2===0)?m:2*m;
  if(B%j!==0)throw Error([m,ep,a,b,c,x,z,j]); ++states;
 }
}
for(const p of [2,3,5,7])for(let k=1;k<=3;k++)for(let d=1;d<=25;d++){
 let H=1; while(H<=d)H*=p; H*=p**(k-1);
 const mod=BigInt(p**k);
 const same=h=>Array.from({length:d},(_,j)=>choose(h,d-j)%mod===0n).every(Boolean);
 if(!same(H)||same(H/p))throw Error([p,k,d,H]); ++witnesses;
}
console.log({states,witnesses});
```
