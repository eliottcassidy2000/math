# An exact sublinear target inversion for the Chan–Pak join families

The [one-apex join census](https://github.com/eliottcassidy2000/math/blob/d23da3d96a00c67f7f9a70d57402ca4a3b246598/01-canon/theorems/THM-4885-one-apex-join-representation-mass-pi2-over-12.md) counts representations by scanning address ranges. For one prescribed target N one can instead **recover every address** with only O(1+sqrt(aN)/c) candidates per fixed profile, under the ordinary positive-profile conditions 1<=a<=c and 0<=b<=a+c. This gives a deterministic O(sqrt(N)) candidate search for a fixed bank and O(N^(3/4)) for the entire two-apex join family (up to logarithmic bit work). It tests exact equality, not only a congruence or proximity to a target.

For example the two prime-frontier targets for p=100000000003, beyond the older contiguous 2^35 census, have these explicit one-apex join addresses:
```
p        : (u,v)=(12,7647337599)
7p       : (u,v)=(0,605011145707) or (0,636069388903).
```
The count formula below constructs the actual tournaments from these addresses. Trial division through sqrt(p) certifies p is prime. These are individual witnesses, not an extension of contiguous coverage.

## Derive the interval of reversed suffixes

Use the archive's one-apex read g(0)=1, g(2u+1)=g(u), g(2u)=g(u)+u+[u odd] for u>0, and e(v)=[v even]. The target is
```
N = a g(v) - b e(v) + c(1+v).
```
The recurrence gives 1<=g(v)<=v+1 (for the nontrivial even bound first use g(u)<= (u+1)/2 at odd u). Thus only addresses in
```
ceil(N/(a+c))-1 <= v <= floor((N+b-a)/c)-1
```
are eligible, intersected with nonnegative v and any requested lower cutoff.

Let B=2^ell and v=B u+r, with 0<=r<B. Let z be the ell-bit reversal of the complement of r. From [the exact split reader](https://github.com/eliottcassidy2000/math/blob/d23da3d96a00c67f7f9a70d57402ca4a3b246598/05-knowledge/results/chanpak_fixed_prefix_exact_gap_20261209/README.md),
```
g(Bu+r)=g(u)+u z+g(r)-1+[u odd][r has leading zero in ell bits].
```
For a fixed high prefix u, put R=N-c(Bu+1)-a g(u). The only remaining large term in the exact equation is a u z; all other terms are in [-b,(a+c)(B-1)+a]. This gives the integer interval
```
ceil((R-(a+c)(B-1)-a)/(a u)) <= z <= floor((R+b)/(a u)).
```
Intersect with [0,B-1], reverse-complement each candidate back to r, and test the original equation exactly. This is exhaustive; using the post-split interval does not discard any solution.

Choose B the largest power of two at most sqrt(aN)/(4(a+c)), or one when this would be less than one. For B>=2, every eligible high prefix has u >= N/[2(a+c)B], by the initial lower bound on v and the choice of B. Therefore each reversed-suffix interval has O(1) integers. The number of prefixes met by the original address interval is
```
O(1 + a N/(c(a+c)B) + b/(cB)) = O(1+sqrt(aN)/c).
```
When B=1 the original interval can be scanned, and the same bound holds since sqrt(aN)/(a+c)<8. For the two-apex case the physical join formula from the cited census is (1+u)(1+v)+g(u)g(v)-e(u)e(v), u<=v. Fix u, apply the profile inversion with a=g(u), b=e(u), c=1+u, and require v>=u. This c bounds a, and summing O(1+sqrt(N/(1+u))) over u<=sqrt(N) gives O(N^(3/4)). Reversal and score evaluation are logarithmic-time digit passes. These are count-representation searches, not a claim that the inverse is nonempty at every target.

## Standalone replay

```js
function g(v){let z=1n;while(v){const u=v>>1n;if(!(v&1n))z+=u+(u&1n);v=u;}return z;}
const e=v=>1n-(v&1n);
function fd(n,d){return n<0n?-((-n+d-1n)/d):n/d;}
function cd(n,d){return -fd(-n,d);}
function inv(N,a,b,c,minimum=0n){
 let vlo=cd(N,a+c)-1n,vhi=fd(N+b-a,c)-1n;if(vlo<minimum)vlo=minimum;
 let B=1n,k=0n;while(16n*(a+c)**2n*(2n*B)**2n<=a*N){B*=2n;k++;}
 let out=[],tested=0;
 function test(v){if(v<vlo||v>vhi)return;tested++;if(a*g(v)-b*e(v)+c*(v+1n)===N)out.push(v);}
 if(B===1n){for(let v=vlo;v<=vhi;v++)test(v);return {out,tested,k};}
 const hiErr=(a+c)*(B-1n)+a;
 for(let u=vlo/B;u<=vhi/B;u++){
  if(!u){for(let j=0n;j<B;j++)test(j);continue;}
  let R=N-c*(B*u+1n)-a*g(u);
  let zl=cd(R-hiErr,a*u),zh=fd(R+b,a*u);
  if(zl<0n)zl=0n;if(zh>=B)zh=B-1n;
  for(let z=zl;z<=zh;z++){let v=0n,p=z;for(let i=0n;i<k;i++){v=(v<<1n)|(1n-(p&1n));p>>=1n;}test(B*u+v);}
 }
 out.sort((a,b)=>a<b?-1:a>b?1:0);
 return {out,tested,k};
}
let checked=0;
for(let a=1n;a<=5n;a++)for(let b=0n;b<=3n;b++)for(let c=1n;c<=8n;c++)for(let N=1n;N<=400n;N++){
 let ans=[];for(let v=0n;c*(v+1n)+a-b<=N;v++)if(a*g(v)-b*e(v)+c*(v+1n)===N)ans.push(v);
 if(inv(N,a,b,c).out.join()!==ans.join())throw Error("bad "+[a,b,c,N]);checked++;
}
const p=100000000003n;
for(let i=3n;i*i<=p;i+=2n)if(p%i===0n)throw Error("not prime");
for(const [N,u,v] of [[p,12n,7647337599n],[7n*p,0n,605011145707n],[7n*p,0n,636069388903n]]){
 if(!inv(N,g(u),e(u),u+1n,u).out.includes(v))throw Error("witness");
}
console.log(checked);
```

Comparison with the [prime-frontier reduction](https://github.com/eliottcassidy2000/math/blob/51f1a88d261f4627890b4db74859928bbe1296e5/research/euler-chan-pak-prime-frontier-and-strong-component-cases.md): a witness with count p or 7p for this prime has exactly one nontrivial strongly connected component (otherwise an ordered factorization would require a count-7 component). Retaining that component gives the strong witness when needed. The method does not prove either full prime lane or the Chan–Pak conjecture, and does not imply a Collatz–tower reduction.
