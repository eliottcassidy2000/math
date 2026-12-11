# The quadratic field label has a limiting size on the exceptional Pollock curve

Sample uniformly from the primitive ordered positive ratios with J=1/9 and height max(A,B,C)<=H. Write F=Q(sqrt(-D)) with D positive squarefree. Then D/H^(2/3) has a nondegenerate, atom-free limiting law. This quantifies how the mass escapes fixed fields despite every fixed field occurring infinitely often. It does not count Pollock representations or the distinct targets in [the aligned-clock overlap theorem](https://github.com/eliottcassidy2000/math/commit/f8cbcf2f7246e01bc277867b324ad98f2decf738).

## An explicit sampler for the limit

Use the [cubic height clock](https://github.com/eliottcassidy2000/math/commit/9c02a8e9b1cd74ed1d7e47e3d170a16e7346bd86): s=z/w in lowest terms, w>0, |s|<sqrt(7/3), s!=±1. Let M(s) be the maximum of (2-s)(1+s)^2, (2+s)(1-s)^2, 7-3s^2. The exact height is w^3 M(s)/epsilon, where epsilon=4 for z,w both odd and 1 otherwise. The squarefree class of AB is the squarefree kernel of
```
                 N = (2w-z)(2w+z) = 4w^2-z^2.
```
Here and below the squarefree kernel is the squarefree part in N=D Q^2, not the radical.

Draw the following data:
1. Draw s with density proportional to M(s)^(-2/3) on the signed positivity interval, and independently U uniform on [0,1].
2. Choose the parity type (z,w) among (odd,even), (even,odd), (odd,odd), with respective weights 1,1,4^(2/3). Set epsilon accordingly.
3. For each odd prime p draw independent E_p>=0 with tail
```
                      P(E_p>=e)=2*p^(1-2e)/(p+1), e>=1.
```
These draws are independent of the first two steps. Set Q_odd=prod p^E_p, finite almost surely.
4. If z is odd, Q_2=1. Otherwise write z=2u. With probability 1/2, corresponding to u even, Q_2=2. In the other half draw j>=2 with P(j=k)=2^(1-k), and take Q_2=2^floor((3+j)/2).

Then the limiting variable is
```
          U * (4-s^2) * (epsilon/M(s))^(2/3) / (Q_2 Q_odd)^2.
```
In particular it is a mixture of positive uniform intervals and has no mass at zero. Its negative moment of order alpha>0 is finite exactly for alpha<1/2. For example the limiting probability that N itself is squarefree is
```
   ((1+4^(2/3))/(2+4^(2/3))) * prod_(p odd)(1-2/(p(p+1))),
```
about 0.551. This is the squarefree probability for the primitive parameter product, not a statement about AB itself.

## Why the sampler works

For a finite set of residue conditions, primitive lattice-point counting gives independent local primitive types at those primes. Conditional on parity, the normalized region for (s,w/H^(1/3)) has density proportional to w/H^(1/3) in the radial coordinate, from the Jacobian of z=sw. Thus the normalized square radius is uniform from zero to (epsilon/M(s))^(2/3), while the parity weights are the area weights above. At any fixed residue class compatible with the parity, the real density is unchanged: applying Möbius inversion in the bounded, piecewise smooth planar region gives the same primitive density per congruence class. The exceptional slopes ±1 do not change these limits.

For p odd, at most one of L_-=2w-z and L_+=2w+z is divisible by p, since a common p divisor would give p|z,w. Among primitive pairs modulo p^k the condition p^k|L_+ leaves exactly p^k-p^(k-1) options for w, each with its one forced z. The denominator is p^(2k)(1-p^(-2)), so the ratio is p^(1-k)/(p+1). Double for the other disjoint form and set k=2e. If z is odd, N is odd. Otherwise w is odd and N=4(w-u)(w+u) for u=z/2. When u is even its valuation is two, and when u is odd one factor w±u has valuation one and the other has valuation j>=2. Direct counting of the two residues u=±w mod 2^j among the odd u gives P(j>=k)=2^(2-k) for k>=2, hence the stated dyadic distribution.

To pass from finitely many local conditions to the entire square divisor, put T=H^(1/3). All sampled parameters are in a box of side O(T). For an odd p>Y with p^2|N necessarily p^2 divides one of the two nonzero linear forms, so p=O(sqrt(T)). For a fixed w in the box there is one residue class of z for either form mod p^2. Summing over w and over these p gives
```
 O(T^2 sum_(p>Y) p^(-2) + T*sqrt(T)) = O(T^2/Y+T^(3/2)).
```
The total sample has order T^2. The remaining finitely many primes, including 2, can have their valuations truncated with arbitrarily small limiting tails by the residue formulas. This proves joint convergence to the displayed sampler and prevents square divisors escaping every fixed prime bank.

For the limiting negative moment, the factor from U is finite for alpha<1; M(s) and 4-s^2 are bounded away from zero on the closed sector. The dyadic factor also has finite 2alpha-th moment for alpha<1. At odd primes the first nontrivial term of E[p^(2alpha E_p)] is of order p^(2alpha-2), and for alpha<1/2 the subsequent tail is geometrically smaller. Thus the product converges below 1/2. At alpha=1/2 it diverges by divergence of the prime reciprocal sum, and monotonicity gives divergence above it. This is a moment assertion for the **limit**, not interchange of finite-sample negative moments with that limit.

### Exact local replay (Node.js)

```js
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
for(const p of [3,5,7])for(let k=1;k<=3;k++){
 const n=p**k;let d=0,z=0;
 for(let a=0;a<n;a++)for(let b=0;b<n;b++)if(a%p||b%p){
  d++;if((4*b*b-a*a)%n===0)z++;
 }
 if(d!==n*n-(n/p)**2||z*(p+1)*p**(k-1)!==2*d)throw Error();
}
for(let k=2;k<=7;k++){
 const n=2**k;let A=0,B=0;
 for(let w=1;w<n;w+=2)for(let u=1;u<n;u+=2){
  A++;if((w-u)%n===0||(w+u)%n===0)B++;
 }
 if(B*2**(k-2)!==A)throw Error();
}
for(let w=1;w<=75;w++)for(let z=-Math.floor(1.52*w);z<=1.52*w;z++)if(gcd(z,w)===1&&Math.abs(z)!==w){
 const N=4*w*w-z*z,A=(2*w-z)*(w+z)**2,B=(2*w+z)*(w-z)**2;
 if(N*(w*w-z*z)**2!==A*B||4%gcd(2*w-z,2*w+z)!==0)throw Error();
}
```

Archive connections: [the squarefree tournament-gap polynomial](https://github.com/eliottcassidy2000/math/commit/b1e2d89be42f3c423cf742257a7aec6914962a44) suggested separating a product into individually marked factors; [the signed Lonely Runner visibility rule](https://github.com/eliottcassidy2000/math/commit/68d195214c3edd7c20af842f579d3743a5a5a9a7) suggested resolving valuations rather than just residues; [the by-value local density audit](https://github.com/eliottcassidy2000/math/commit/49e15115c6d6536b6575019d749403a11c100610) suggested making the uniform tail estimate explicit before multiplying local densities.
