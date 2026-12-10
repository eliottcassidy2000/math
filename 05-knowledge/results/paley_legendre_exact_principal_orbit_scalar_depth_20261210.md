# Exact principal conjugacy orbits on dyadic Legendre charts

This refines [the full nonscalar torsion-class bound](https://github.com/eliottcassidy2000/math/commit/ee796a65868ce628e7cc0c60866cb4d5c40c8c59), using [the explicit product level 32](https://github.com/eliottcassidy2000/math/commit/a44fe60a27a307d5040f1f2c54cabf9d27c470f9). It counts the geometric orbit inside a full class, without merging classes with the same trace.

Let A be an invertible 2×2 matrix modulo 2^m. Let h≤m be its maximal scalar depth, so for h<m write A=aI+2^h B with B nonscalar mod 2. Put k=max(m-h-b,0), where b≥2 is a fixed principal level. Let epsilon=1 when tr B is even, and 0 otherwise. The parity does not depend on the lift of a. The orbit under the principal level-2^b subgroup of SL₂ has exactly

    1                  if k=0,
    2^(2k-epsilon)    if k>0.

The even reduced-trace case genuinely loses one bit. It includes both a scalar-looking nonscalar lift (a repeated-root B) and, for instance, a unipotent direction. For an odd underlying prime ell, with b≥1, the corresponding orbit is exactly ell^(2k), with no parity split.

## Stabilizer proof

When m-h≤b the action is trivial. Otherwise reduce the acting group to modulus 2^N with N=m-h. Commutation with A is exactly commutation with B at this lower depth. The reduction on principal special-linear groups is surjective, for example by choosing the three entries (top-left odd and off-diagonals at the prescribed depth) and solving for the fourth. Thus the acting quotient has order 2^(3k).

Write an element as I+2^b Y with Y read mod 2^k. The centralizer condition says [Y,B]=0 mod 2^k. A nonscalar binary matrix has a cyclic vector: if every nonzero vector were an eigenvector, two basis vectors and their sum would force it to be scalar. Lifting such a vector gives the basis (v,Bv) over Z/2^k, in which a commuting endomorphism is determined by its first column. Hence Y=xI+yB and there are precisely 2^(2k) invertible principal matrices before imposing determinant one.

The determinant image is the full group 1+2^b Z/2^N when tr B is odd. Indeed on Y=yB the normalized determinant change is (tr B)y+2^b(det B)y², whose difference between two inputs has exactly the valuation of their difference. If tr B is even then the determinant is always 1 mod 2^(b+1), because tr Y is even. Scalar squares (1+2^b x)² fill 1+2^(b+1) Z/2^N: their normalized change x+2^(b-1)x² is again an isometry. Thus the determinant image has order 2^(k-epsilon). Divide the centralizer count by this image order and apply orbit–stabilizer. For odd ell the normalized scalar-square change has unit linear coefficient 2, so the determinant image is always full.

## Application to a prescribed marked class

In distinct Legendre Möbius charts, the product subgroup of the principal level 2^b acts independently, using b=5 unless fixed bounded-depth marks raise it. For a compatible class with scalar depths h_i, its cardinality in the marked geometric coset is at least the product of the exact subgroup orbit sizes above. With r charts, the [rank-weighted detector error](https://github.com/eliottcassidy2000/math/commit/81abc55735024186fab760413e8decbc45197ee1) before box smoothing is consequently

    O_(b,r)( 2^[3rm - sum_i (m-h_i-b)_+] / sqrt(p) ).

This supplies a valuation-resolved sufficient range for full-class product Sato–Tate: if the exponent of 2 is at most (1/2−delta) log₂ p, fixed delta>0, the error tends to zero. For all h_i=O(1) this is the known quarter-log range; for h_i=m it gives the unconditional sixth-log range. The exact orbit size concerns the principal subgroup, not the entire arithmetic conjugacy class, which may be larger. Compare the different arithmetic obstruction that the trace is fixed mod 2^(m+h_i).

The depth itself has a cheap exact mass in any fixed principal coset of determinant p. For b≤s≤m, the fraction of matrices scalar mod 2^s is

    N_s 2^(-3(s-b)),

where N_s counts square roots a of p mod 2^s such that aI reduces to the prescribed matrix mod 2^b. Each admissible root is one distinct level-s congruence class; its fiber has that mass because the determinant-one principal group has 2^3 choices per additional level. The root count is at most four; subtract consecutive tail terms for the mass of any exact depth. For example, in the coset reducing to the identity mod 32, with p=1 in the 2-adic determinant calculation, the fraction scalar mod 64 is 1/4 rather than 1/8: both 1 and 33 square to 1 there and reduce to 1 mod 32. The product subgroup version gives an independent depth distribution once its fixed cosets are chosen; it is not a claim that the larger geometric image is one coset.

## Exact finite replay

The following tests odd and even reduced trace at every scalar depth, plus a scalar matrix. The three runs enumerate 11, 13, and 15 orbits.

~~~js
function audit(m,b){
  const n=2**m,l=2**b, mod=x=>((x%n)+n)%n;
  const mul=([a,b,c,d],[e,f,g,h])=>[mod(a*e+b*g),mod(a*f+b*h),mod(c*e+d*g),mod(c*f+d*h)];
  const group=[];
  for(let a=1;a<n;a+=l){let ia=1;while(mod(ia*a)!==1)ia+=2;
  for(let c=0;c<n;c+=l)for(let e=0;e<n;e+=l)group.push([a,c,e,mod((1+c*e)*ia)]);
  }
  if(group.length!==2**(3*(m-b)))throw Error('group size');
  let checked=0;
  const check=(A,h,even)=>{
    const K=new Set(group.map(B=>mul(mul(B,A),[B[3],mod(-B[1]),mod(-B[2]),B[0]]).join(',')));
    const k=Math.max(0,m-h-b), expected=k===0?1:2**(2*k-Number(even));
    if(K.size!==expected)throw Error(JSON.stringify([A,h,even,K.size,expected]));
    checked++; 
  };
  for(let h=0;h<m;h++){
    const s=2**h;
    check([1,s,0,1],h,true);
    check([1,s,s,mod(1+s)],h,false);
  }
  check([3,0,0,3],m,true);
  return checked;
}
console.log([audit(5,2),audit(6,3),audit(7,5)]);
~~~
