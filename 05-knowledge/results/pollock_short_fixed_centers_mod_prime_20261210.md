# Four tetrahedral slots cover every prime residue with short fixed centers

For every odd prime p there is a single positive integer center a=O(p^(3/4)) such that the four positive ordinary tetrahedral summands with centered indices

    a−u, a+u, a−v, a+v    (0≤u,v<a−1)

cover **every residue modulo p** as the two radii vary. The same center is used in both pairs; it is chosen once for p, not separately for each target. In particular every residue has a representative by four positive tetrahedral numbers of total size O(p^(9/4)), with these fixed centers.

This complements the [fixed-center modular construction at arbitrary modulus](https://github.com/eliottcassidy2000/math/commit/54f9b9980d93a1734acf63311366071fb90b2023): for a prime the centers need not be of order p, and there is no fifth correction. It does not give a representation of a designated target as an integer. A residue may be attained far above its least representative.

## Square-root cancellation on a conic

Write e_p(x)=exp(2πix/p). For s≠0 let

    C_s(A,B)=Σ_(u²+v²=s over F_p) e_p(Au+Bv).

Orthogonality and the quadratic Gauss identity give

    C_s(A,B) =
       p·1_[(A,B)=(0,0)]
       + χ(−1) Σ_(λ≠0) e_p(−λs−(A²+B²)/(4λ)).

Indeed the λ=0 term is the first expression, and the product of the two one-dimensional completed sums contributes χ(−1)p at λ≠0, before the orthogonality division by p. At (A,B)=(0,0), the value is p−χ(−1). At every other frequency the Kloosterman bound gives |C_s(A,B)|≤2√p when the inverse-frequency coefficient is nonzero; when it is zero the remaining sum is −1. See [Harcos’s proof of the Weil bound](https://www.renyi.hu/~gharcos/weil.pdf). The case s=0 is deliberately excluded from this estimate and will be solved by the zero radii.

## A positive weight avoids the completion logarithms

Let L=ceil(2p^(3/4)), and assume first that p is large enough that L+1<p. Put I={0,...,L−1} in F_p and

    W(u)=L^(-1) · #{(x,y)∈I² : x−y=u}.

The weight is nonnegative, supported on representatives −(L−1),...,L−1, and satisfies W(0)=1. Its Fourier transform is L^(-1)|widehat(1_I)|², with nonnegative real values, total sum p and value L at frequency zero. Fourier inversion and the conic bound then yield

    Σ_(u²+v²=s) W(u)W(v)
      ≥ L²(p−χ(−1))/p² − 2√p.

The main term exceeds 2√p for this L. Positive mass yields a representation by radii of absolute value at most L−1, and the signs can be changed since only their squares matter. A sharp interval indicator in place of W would spend an unnecessary Fourier L¹ logarithm in each coordinate.

Now take a=L+1. The two-pair identity for T(x)=(x³−x)/6 is

    T(a−u)+T(a+u)+T(a−v)+T(a+v) = 4T(a)+a(u²+v²).

All four centered indices are at least 2, hence all four T-values are positive; a is a unit mod p. Apply the preceding argument to s=(N−4T(a))/a when s≠0 and choose u=v=0 when s=0. For the finite number of smaller odd primes with the size condition not satisfied, instead take a=p+1 and allow 0≤u,v≤p−1. All residues are then available in each variable; there are p−χ(−1)>0 solutions when s≠0, and again the zero pair handles s=0. Enlarging the absolute size constant handles those primes.

For comparison, any two fixed positive centers a,b whose complete radius rectangles cover p residues must have ab≥p simply by counting pairs; therefore max(a,b)≥√p. The present theorem is an upper bound of order p^(3/4), not a claim of optimality.

## Independent small check

~~~js
for(let p=3;p<=701;p+=2){
  if(Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).some(q=>p%q===0))continue;
  const L=Math.ceil(2*p**0.75), a=L+1<p?L+1:p+1;
  const S=new Set(), T=x=>(x**3-x)/6;
  for(let u=0;u<a-1;u++)for(let v=0;v<a-1;v++){
    const n=T(a-u)+T(a+u)+T(a-v)+T(a+v);
    if(n!==4*T(a)+a*(u*u+v*v))throw Error([p,a,u,v]);
    S.add(n%p);
  }
  if(S.size!==p)throw Error([p,a,S.size]);
}
~~~
