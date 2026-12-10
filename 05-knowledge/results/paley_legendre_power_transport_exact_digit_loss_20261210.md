# Frobenius powers lose exactly a specified number of torsion digits

This continues the [cyclic-basis decoder](https://github.com/eliottcassidy2000/math/commit/9e48f34f047e89e7e352bdf5aa8572b4406c02f4) and [Euler's volume-label transport](https://app.slack.com/archives/C0CR5PHT4LR/p1796903534331189). The following answers a different question: how much of the whole matrix class survives the power at a prescribed modulus? It includes the depth-one exceptional rail before the level-4 behavior stabilizes.

Let A be a nonscalar invertible integral 2-adic 2×2 matrix with odd scalar reduction modulo 2. Write h≥1 for its exact scalar depth, and τ for its trace. For k≥1 the exact scalar depth of A^k is

    h + e,   e=0                               if k is odd,
             e=v₂(τ)+v₂(k)−1                  if k is even.

If τ=0, every even power is scalar. For h≥2, v₂(τ)=1, so e=v₂(k) for all k. But at h=1 the first squaring can lose arbitrarily many extra digits: A=[[1,2],[0,7]] has h=1 and τ=8, hence A² is scalar to depth 4, not 2.

More precisely, *within a fixed characteristic polynomial*, powering modulo 2^m has exactly the same fibers as reducing the original matrices modulo 2^max(m-e,0). This is true for matrices and for conjugacy under any fixed subgroup of integral invertible matrices, including the principal comparison group or the geometric image. Thus whenever the residual level of the normalized matrix remains above the bit's cut, its relative cyclic-basis orientation survives. Below that cut, it disappears by literal reduction rather than changing under an unresolved comparison.

## Proof by the two-term power expansion

Cayley–Hamilton gives A^k=P_k I+Q_k A, with P_k,Q_k determined by the trace and determinant. If A=aI+2^h B with B nonscalar mod 2, then A^k=(P_k+Q_k a)I+2^h Q_k B, so its scalar depth is exactly h+v₂(Q_k). For odd k, expand the power in B. The linear coefficient after removing 2^h is k a^(k−1), a unit; all higher coefficients are even, and reducing powers of B to I and B is integral. Thus Q_k is a unit. If the starting depth is at least two, its trace has valuation one. The first square at any initial depth obeys

    A² = τ A − (det A) I.

That first square, when nonscalar, has depth h+v₂(τ)≥2. Every further square increases scalar depth by exactly one, and the final odd power does not change it. This proves the formula with no residue-lift assumption beyond the odd scalar mod 2.

For A and C with the same characteristic polynomial, P_k and Q_k are literally the same. Hence for any permitted g,

    g A^k g^(-1) − C^k = Q_k (g A g^(-1) − C).

Both directions of the class equivalence follow by division by the unit part of Q_k and reduction at level m-e. The inverse on the image is constructive: subtract the known P_k I, divide out 2^e in the residue, then invert Q_k/2^e at level m-e. If e≥m all classes collapse on that register. The same proof works for a chart with chosen finite marks by using their stabilizer as the allowed subgroup.

For odd residue characteristic ell and a unit scalar mod ell, there is no special first square: e=v_ell(k) at every h≥1. Indeed after dividing the binomial expansion by ell^(h+v_ell(k)), the j≥2 term is divisible by ell by h(j−1)−v_ell(j)≥1, and the linear term is a unit. Again the fixed-characteristic-polynomial fiber equivalence follows. All these assertions concern mathematical lift and class transport; they do not identify arbitrary matrices as Frobenius of an actual rational-point chart.

## Finite replay

This checks all scalar-mod-2 matrices with entries from [0,15] and all powers 1 through 16 at modulus 4096, including scalar cases interpreted by clipping the depths to 12.

~~~js
const M=4096, mod=x=>((x%M)+M)%M;
const v=x=>{x=mod(x);if(x===0)return 12;let n=0;while(!(x%2)){x/=2;n++;}return n;};
const mul=([a,b,c,d],[e,f,g,h])=>[mod(a*e+b*g),mod(a*f+b*h),mod(c*e+d*g),mod(c*f+d*h)];
const depth=([a,b,c,d])=>Math.min(v(a-d),v(b),v(c));
let checked=0;
for(let a=1;a<16;a+=2)for(let b=0;b<16;b+=2)
for(let c=0;c<16;c+=2)for(let d=1;d<16;d+=2){
 const A=[a,b,c,d],h=depth(A);let P=[1,0,0,1];
 for(let k=1;k<=16;k++){
   P=mul(P,A); const predicted=Math.min(12,h+(k%2?0:v(a+d)+v(k)-1));
   if(depth(P)!==predicted)throw Error(JSON.stringify([A,k,P,predicted]));
   checked++;
 }
}
if(checked!==65536)throw Error(checked);
~~~
