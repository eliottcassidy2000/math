# A repeated root in the normalized clean limit rules out finite repair

The [normalized-limit test](https://github.com/eliottcassidy2000/math/blob/bda560008759892a556246a34f9b2bcc5663b5f4/research/gilbreath-clean-tail-permanent-nonreal-below-binomial-variance.md) leaves the repeated-real-root case open. In fact the exact criterion for an infinite clean bank (all rates 0<p_i<1/m and sum p_i² finite) is:

**A count polynomial of degree m becomes Poisson–binomial at a finite cutoff iff its normalized limiting polynomial has m distinct real roots.** In particular a repeated real root in the limit is a certificate of *no* finite repair. This applies to arbitrary incoming count laws of full degree m, not only to the [rational-bias gadget](https://github.com/eliottcassidy2000/abstract-structures/blob/bd8dfb241e06918a9f2169fedf9d302df15203fa/concepts/guarded-computation/off-core-crt-rational-bias-clean-tail-thresholds.md).

## Why the closure is strict

Use the normalized variable x=(z−1)s, where s is cumulative one-site survival. A step of rate p multiplies the coefficient of x^j by (1−jp)/(1−p)^j. This is the operator f(y)−p y f'(y) at y=x/(1−p). It fixes the constant coefficient, is diagonal and commutes with every other step. Its full infinite product exists coefficientwise and keeps the degree: each factor is positive and for fixed j differs from one by O_j(p²).

On a real-rooted f with only negative roots, the operator strictly reduces each inherited multiplicity by one and every new root is simple and negative. Indeed for a root ρ of multiplicity d the coefficient of (y−ρ)^(d−1) in f−py f' is nonzero because ρ<0 and p>0. Divide out all such inherited powers. At the distinct old roots, the resulting values have alternating signs, proportional with a positive multiplier to the products of differences of the distinct roots. There is a new root in each successive gap, and one to the left of the leftmost root because the leading coefficient is multiplied by 1−mp>0. These exhaust the degree of the quotient.

Now suppose some finite prefix is Poisson–binomial. Reserve any m−1 future primes, and take the normalized infinite limit of the other primes first. Every intermediate polynomial is real-rooted and the limit retains degree, constant 1 and nonnegative coefficients, so its roots are negative. Apply the reserved m−1 operators afterward: multiplicity reduction makes the full limit simple. It is the same limit because the diagonal operators commute. Conversely, simple real roots of the limit have disjoint sign-changing brackets that persist at all sufficiently late finite prefixes. Those finite PGFs have nonnegative coefficients and no positive real roots in z, so complete real-rootedness is equivalent to Bernoulli factorization. The m=1 case is immediate.

## The all-or-none three-site bias has a strict repair threshold

Suppose all three retained sites are initially live with probability b>0, and none live otherwise (the off-core reports are frozen). For the deterministic all-live branch let the normalized clean-limit polynomial be G. The mixed limit is 1−b+bG. G has simple negative roots by the result above; its local maximum is positive and its local minimum g is negative. The mixed limit has three distinct real roots exactly when **b>1/(1−g)**. At equality the limit has a double root and no finite bank along the chosen continuation has repaired it. This is a different threshold from any one factorial-moment test.

For the actual clean-prime continuation p>335 with eleven protected residues, write G(x)=1+3x+3Ax²+Bx³, with A=K₂(∞), B=K₃(∞). The all-live mass threshold is rigorously in **(0.999980, 0.999985)**; the midpoint-scale numerical estimate is about 0.9999824. Thus even a comparatively small all-clear branch may prevent factorization forever. The calculation assumes a full clean continuation using all primes p>335, not a specified engineered chart whose collision span might extend farther.

### Integer certificate for the numerical bracket

A and B per-prime factors are 1−1/d² and 1−3/d²−2/d³ for d=p−12. The sum of remaining 1/d² beyond 2,000,000 is at most (1,999,989)^(−2)+1/[2(1,999,989)] using odd integers, justifying the outward subtractions in the replay (B losses are at most 3+2/1,999,989 times larger). The derivative signs bracket the local minimum in (−0.9800,−0.9790); G'' is positive there and |G'|<10^−4. Hence evaluating at −0.9795 leaves at most 5·10^−8 additional uncertainty.

```js
const X=2000000,V=new Uint8Array(X+1),S=10n**21n;
let A0=S,A1=S,B0=S,B1=S;
const ceil=(a,b)=>(a+b-1n)/b;
for(let p=2;p<=X;p++)if(!V[p]){
 if(p*p<=X)for(let v=p*p;v<=X;v+=p)V[v]=1;
 if(p<=335)continue;
 const d=BigInt(p-12),d2=d*d,d3=d2*d;
 A0=A0*(d2-1n)/d2; A1=ceil(A1*(d2-1n),d2);
 B0=B0*(d3-3n*d-2n)/d3; B1=ceil(B1*(d3-3n*d-2n),d3);
}
A0-=251n*S/1000000000n;B0-=754n*S/1000000000n;
const D=10000n,l=-9800n,r=-9790n,w=-9795n;
const g=(A,B,x)=>S*D**3n+3n*S*D**2n*x+3n*A*D*x*x+B*x**3n;
const d=(A,B,x)=>3n*(S*D**2n+2n*A*D*x+B*x*x);
const dL=x=>d(A1,B0,x),dH=x=>d(A0,B1,x),scale=S*D**2n;
if(!(dH(l)<0n&&dL(r)>0n&&A0*D+B1*l>0n&&
     10000n*dL(l)>-scale&&10000n*dH(r)<scale))throw Error("critical point bracket");
const scale3=S*D**3n;
if(!(1000000n*g(A0,B1,w)>-19n*scale3&&1000000n*g(A1,B0,w)<-16n*scale3))
 throw Error("value bounds");
console.log("minimum in (-0.00001905,-0.000016); critical all-live mass in (0.999980,0.999985)");
```

The same reservation argument applies to any finite marked prefix and independent clean continuation with nonzero degree-preserving factors. It says nothing about endpoint primality.
