# Prime-power valuation law in the full two-digit narcissistic census

The [unit-wheel transfer](https://github.com/eliottcassidy2000/abstract-structures/blob/30aa4d5cc198615f26c705e0d475ad32c9640587/abstract-concepts/armstrong-fixed-wheel-full-census-to-primitive-transfer.md) removes a local branch whenever the represented number n must be a unit. Keeping that branch gives the entire prime-power law, including nonunit and coupled tests.

For a fixed prime p the local digit law of the full census is a mixture:
```
mass p/(p+1):       a,t Haar independent, c=1+at;
mass (p−1)p^(−e)/(p+1), e≥1:   (a,c)=(p^e A,p^e C),
                             A Haar among units, C Haar unrestricted, independent.
```
The law holds after reducing modulo any fixed p-power. For a fixed finite wheel the branches are independent across the primes, before applying any coupled test. This is a local mixture for marked two-digit incidences, not a finite-sample equality.

## The branch discarded by a unit test

Use the existing [coprime harmonic chart](https://github.com/eliottcassidy2000/abstract-structures/blob/393853f8f594724998123901d57e86b899be1943/abstract-concepts/armstrong-two-digit-crt-valuation-simplex.md): a=uv, c≡0 mod u, c≡1 mod v, and locally (u,v) is Haar conditioned on not both divisible by p. Unit u has mass p/(p+1) and yields the carry law. For v_p(u)=e≥1, v is a unit, and the conditional distribution of a/p^e is Haar on units. The c progression has only the local restriction c≡0 mod p^e, hence c/p^e is independent Haar; the chart's finite parity-and-residue counting justifies the reduction and independence. This proves the mixture for arbitrary fixed-wheel events, whether or not n is a unit. At primes where n is required to be a unit, all the e≥1 summands disappear, recovering the old factor p/(p+1).

## A closed generating function for the represented value

Let Z be Haar in Z_p and H_p(z)=E z^(v_p(1+Z²)). Then for the represented integer n=a²+c²,
```
E z^(v_p(n)) = 1/(p+1) + [(p−1)/(p+1)] H_p(z)/(1−z²/p).
```
In the carry branch, p|a has unconditional mass 1/(p+1), and then n is a unit. The rest of that branch supplies exactly the e=0 term of the series: a is a unit, c unrestricted, and c/a Haar. The e≥1 terms supply the same root law shifted by 2e.

For p≡3 mod 4, H_p=1. For split odd p, the coefficient at zero is 1−2/p, and at j≥1 is 2(1−1/p)p^(−j) by the two Hensel branches. At p=2, H_2(z)=(1+z)/2, since an odd square plus one is exactly 2 mod 8. Thus for every j≥1,
```
Pr(p^(2j) | n) = [p/(p+1)]p^(−j)
              + [2/(p+1)](p^(−j)−p^(−2j)) · 1_{p≡1 mod 4}.
```
In particular, at any odd inert prime the primitive carry face never contributes a square factor, whereas in the full census the p²-divisible fraction is 1/(p+1). For a fixed squarefree-candidate wheel (test p²∤n at each listed p), the surviving fractions at 2,3,5,7 are **2/3, 3/4, 39/50, 7/8** respectively; multiply across those primes. These positive masses are compatible with zero limiting squarefree density in the *full* census: globally a squarefree n must have gcd(a,c)=1, and that fixed-face count is O(√X log X) against the full order √X(log X)². This upper bound does not give a squarefree asymptotic even on the primitive face.

The direct replay compares finite capped valuation histograms from the coprime chart to the formula at both inert and split primes and at 2. The point is to track the missing prime-power branch, not to infer a twin-prime bias or to interchange the limits over X and the wheel.

```js
function test(p,k){
 const m=p**k,v=x=>{let j=0;while(j<k&&x%p===0){x/=p;j++;}return j;};
 const F=Array(k+1).fill(0),G=Array(k+1).fill(0);let T=0;
 for(let u=0;u<m;u++)for(let w=0;w<m;w++){
  if(u%p===0&&w%p===0)continue;
  const a=u*w%m,P=p**v(u),Q=p**v(w);
  for(let c=0;c<m;c+=P)if((c-1)%Q===0){F[v((a*a+c*c)%m)]+=P*Q;T+=P*Q;}
 }
 G[0]=1/(p+1);
 const h=z=>v(1+z*z);
 for(let e=0;e<k;e++){
  const w=(p-1)/(p+1)/p**e;
  for(let z=0;z<m;z++)G[Math.min(k,2*e+h(z))]+=w/m;
 }
 G[k]+=p**(1-k)/(p+1);
 for(let j=0;j<=k;j++)if(Math.abs(F[j]/T-G[j])>1e-10)throw Error([p,k,j,F[j]/T,G[j]]);
 return F.map(x=>x/T);
}
const A=[[2,4],[3,3],[5,3],[7,2],[13,2]].map(([p,k])=>test(p,k));
for(const [j,z] of [[0,2/3],[1,3/4],[2,39/50],[3,7/8]])if(Math.abs(A[j][0]+A[j][1]-z)>1e-12)throw Error([j,z]);

```
