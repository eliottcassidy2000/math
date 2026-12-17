# Large-prime guards: one-erasure robustness has a different leading loss

The [large-guard coverage law](https://github.com/eliottcassidy2000/math/blob/22fdaa6ec3fe6c24c19468b1cd41d6430943a1e5/research/gilbreath-stride-eight-crt-large-guard-coverage-and-ranking-return.md) keeps the number of still-uncovered holes to compute ordinary coverage. The [finite stress census](https://github.com/eliottcassidy2000/math/blob/35e9bf7e0d450ae41de9bbf9bd8de9c537785373/research/heraclitus_gilbreath_stride8_crt_guard_erasure_sharp_loss.md) shows why single owners matter when any one guard is erased. In the large-prime regime we can count that extra loss without retaining the hole names.

Fix a translated admissible tuple of k marks, its holes, and any base guard bank. Condition on keeping all marked addresses units. Let H₀,H₁ count the holes with zero and exactly one base guard, and let h be the total number of holes. New guards are all strictly larger than the span in half-address units and do not repeat any base guard. For a fresh prime q let w_q=q−k; each named hole has probability 1/w_q of being chosen, and no pair can be hit by the same q. Assume w_q>2 (as in the endpoint applications).

## Exact propagation and leading error

The exact finite Markov state for resistance to a lost guard is (H₀,H₁). A new q takes it to (H₀−1,H₁+1) with probability H₀/w_q, to (H₀,H₁−1) with probability H₁/w_q, and otherwise leaves it unchanged. Success is state (0,0). These transition operators commute since each is I+G/w_q for one common matrix G. The same proof works for any number of guard erasures by keeping all coverage multiplicities below the required threshold.

Define
```
P0 = product_q (1−1/w_q),    T1 = sum_q 1/(w_q−1),    T2 = sum_q 1/(w_q−2).
```
Then the failure probability F for one erased guard satisfies
```
0 ≤ P0[(1+T1) E[H₀]+E[H₁]] − F ≤ binom(h,2) P0² (1+T2)².
```
The expected number of failing holes gives the middle expression before subtracting F. A zero-covered hole needs two fresh hits and fails with probability P0(1+T1); a single-covered hole needs one and fails with probability P0. For two named holes we can upper-bound their joint failure by allowing each at most one fresh hit, even if one was already singly covered. The exact latter probability is
```
product_q(1−2/w_q) · [1+2T2+T2²−sum_q 1/(w_q−2)²].
```
Indeed if both holes are hit once, their two hits must be at different primes. Bounding the product by P0² and applying the first two Bonferroni bounds gives the display. This does not assume independence of different holes' cover counts.

Consequently, as all sufficiently large guard primes are added, no single-owner heuristic gives the leading *robust* failure rate when E[H₀]>0. Since T1=log(1/P0)+O(1), the chief term is E[H₀]·P0·log(1/P0). This logarithmic factor is absent in ordinary coverage. The conclusion uses the divergence of the prime reciprocal sum and convergence of the squared reciprocal sum. As each failure tends to zero, any strictly separated raw tuple-score winner also eventually returns as the winner after imposing robustness on the search classes, without an assertion about any actual prime run.

## What differs at the base cutoff

At 47 the expected initial counts for the full-score winner and the winner after the ordinary CRT cover restriction are as follows, for a uniform *marked-unit* start class (not conditioned on it already being a cover):

| Menu and template | E[H₀] | E[H₁] |
|---|---:|---:|
| 27 raw | 1758082/255645 | 2669629/78660 |
| 27 cert | 1556924/289731 | 7260404/200583 |
| 25 raw | 1464313/175104 | 1600700609/55157760 |
| 25 cert | 436497353/63669760 | 17887560049/573027840 |

The certified winner in each menu already has a smaller leading robustness-deficit coefficient E[H₀], even though it has *more* singly covered holes on average. The two-column distinction matters; a small exact-class ranking at 47 cannot be extrapolated merely by comparing E[H₁]. These expectations need no full CRT enumeration: for each hole multiply its independent Bernoulli generating factors through 47 (some primes cannot cover that hole), and sum the constant and linear coefficients over holes.

```js
const rows=[[27,"raw","1758082/255645","2669629/78660",[2,4,4,0,0,2,0,4,4,2,4,2,2,0,2,2,0,2,0,0,4,2,4,4,0,0,2]],[27,"cert","1556924/289731","7260404/200583",[2,4,4,0,0,2,0,4,4,2,0,2,2,0,2,2,4,2,0,0,4,2,4,4,0,0,2]],[25,"raw","1464313/175104","1600700609/55157760",[0,2,2,4,4,2,4,2,2,0,2,0,0,2,0,0,2,2,4,4,2,4,2,2,4]],[25,"cert","436497353/63669760","17887560049/573027840",[0,2,2,4,4,2,4,2,2,0,2,0,0,2,0,0,2,2,4,4,2,4,4,2,0]]];
const prime=p=>{for(let q=2;q*q<=p;q++)if(p%q===0)return false;return p>=2};
const P=Array.from({length:48},(_,i)=>i).filter(p=>p>2&&prime(p)),g=(a,b)=>b?g(b,a%b):a;
for(const [n,label,z,o,w] of rows){
 const x=w.map((e,j)=>(8*j+e-w[0])/2),S=new Set(x),H=Array.from({length:x.at(-1)+1},(_,i)=>i).filter(i=>!S.has(i));
 const R=P.map(p=>[p,new Set(x.map(a=>a%p))]),D=R.reduce((s,[p,A])=>s*BigInt(p-A.size),1n);
 let z0=0n,z1=0n;
 for(const h of H){
  let a=1n,b=0n;
  for(const [p,A] of R){const r=BigInt(p-A.size),c=A.has(h%p)?0n:1n;b=b*(r-c)+a*c;a*=r-c;}
  z0+=a;z1+=b;
 }
 const F=a=>{const t=g(a,D);return (a/t)+"/"+(D/t)};
 if(F(z0)!==z||F(z1)!==o)throw Error(n+"/"+label);
}
```

This is a conditional CRT model and an exact noise-resilience calculation for certificates, not a bound on actual prime-run length or a solution of the leading Gilbreath wall.
