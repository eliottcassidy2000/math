# Erdős #49: a local Hall barrier for small cofactors

2026-12-11. This combines the [prime replacement and perfect-power lemma](https://github.com/eliottcassidy2000/math/commit/f42054e46de49462c87ed97763b5dbac096ce4f4) with the ordered ratio blocks in [Tao's totient paper](https://arxiv.org/html/2309.02325v4), especially Lemmas 1.6 and 2.1 and the dyadic calculation in Proposition 4.5. The conclusion is restricted-family exactness up to O(1), not the general asymptotic again.

**Theorem.** Fix c<1/log 4 with c>0. There is η>0 such that, in addition to all primes and perfect powers, one may admit all composites n=dq with q>d prime and

    2≤d≤exp(η√log n),  and, if d is a power of 2,  d≤c log n.

The maximum length of a strictly increasing totient chain in the allowed numbers up to N is π(N)+E(N)+O(1). Here E(N) counts prime squares p²≤N with no prime in [p²−p+1,p²). The O(1) is independent of N. In particular all cofactors d up to any fixed power of log n are allowed in the non-dyadic classes, while the dyadic class is treated through a fixed multiple of log n. The constant 1/log 4 is a limit of the uniform local density argument, not a sharp threshold for actual chain excess.

## Local capacity, including the dyadic branch

At a candidate endpoint X, let D=floor(exp(η√log X)), h=X/(10D²), and consider a selected strict chain of the new composites in [X−h,X]. All their cofactors are at most D. Write τ_d=φ(d)/d, so φ(dq)=τ_d(dq)−φ(d). Different ratios are separated by at least 1/D². A decrease of ratio along the chain is impossible: the loss of at least X/D² in the affine leading terms cannot be offset by h+D. Therefore the ratios occur in increasing blocks, each occupying a subinterval, with total subinterval length at most h. The largest prime in the reduced denominator of τ_d is the largest prime dividing d; removing its factor (p−1)/p and iterating shows that τ_d determines rad(d). For each fixed radical R the total reciprocal weight is ∏_(p|R)1/(p−1). It is at most 1/2 except for R=2 (and the excluded prime branch d=1).

For a ratio block on an interval J⊂[X−h,X] we may overcount by allowing every corresponding d at most D, with the dyadic cutoff c log X. Tao's Lemma 1.6 applied to J/d gives at most
       
    ∫_J Σ_d [1/(d log(t/d))] dt + O(D X exp(−c₀√log X))

when summed over *all* ratio blocks; each cofactor occurs in at most one ratio block and constants absorb endpoints. Compared with 1/log t, a non-dyadic block has a density gap approaching at least 1/2, since log D=o(log X). For the dyadic block put K=floor(log₂(c log X)). Its density times log t is at most

    Σ_(j=1)^K 2^(−j) [1 + j log 2/log t + O(j²/(log t)²)]
    ≤ 1 − 1/(c log X) + (log 4)/log t + O(1/(log X)²).

Here 2^K≤c log X, Σ j2^(−j)=2 and Σ j²2^(−j) is finite. Because c<1/log 4, there is a fixed γ>0 such that all ratio blocks have density at most (1−γ/log X)/log t for large X. Thus the number of selected new composites in the whole window is below its prime count by ≫h/(log X)². For this use η sufficiently small that 3η<c₀, letting the exponential prime-number-theorem error be absorbed by the margin. The margin tends to infinity much faster than √X log X.

## Convert the local deficit to a global matching

For a selected composite n=dq in this new family the final window [n−h,n) lies in its blocker interval: n−φ(n)≥n/d≥n/D, using any prime divisor of d in the Euler product. First reserve the perfect-power assignments of the linked prime-replacement note, including one prime for every nonisolated square. Those assignments can all be taken above half the corresponding composite once it is sufficiently large. Therefore at most O(√n log n) of those reserved primes lie in the current window, since their associated powers are at most 2n apart from the fixed small exceptions.

Now process the selected new composites in increasing order, beyond a fixed cutoff. Every previously assigned prime in the current window belongs to a previously processed composite also in that window: its prime is smaller than its composite, which is smaller than n. The local strict-chain bound leaves a margin ≫h/(log n)², greater than the perfect-power reserves, endpoint errors and the current requested slot. A distinct blocker can therefore be assigned at every step. The few small uncharged composites and the isolated squares are the only possible surplus over the primes. The reverse bound is the explicit insertion of all isolated squares; their blocker sets are disjoint and empty, and their totients are in order. This proves the theorem.

The strict-chain condition is used locally, not as a density estimate for the whole allowed family. Dropping it would falsely add all `1/d` weights from different radicals within the same prime window. A useful next test is whether actual inversions and ties in the dyadic ratio block pay for the remaining positive density term when c≥1/log 4. This is also where the small-cofactor barrier meets the conditional obstruction in Tao's Proposition 4.5.

## Finite mixed-family replay

Use the log-squared cutoff for non-dyadic cofactors to make the sample reasonably dense, and c=0.7 for dyadic ones. This checks the actual strict LIS including prime squares and all perfect powers; it is not the eventual analytic proof.

```js
const N=600000, phi=Uint32Array.from({length:N+1},(_,i)=>i), prime=new Uint8Array(N+1), pp=new Uint8Array(N+1), small=new Uint32Array(N+1);
for(let p=2;p<=N;p++)if(phi[p]===p){prime[p]=1;for(let n=p;n<=N;n+=p)phi[n]-=phi[n]/p;}
for(let d=2;d<=Math.log(N)**2;d++)for(let q=d+1;q*d<=N;q++)if(prime[q]){
 const n=d*q, lg=Math.log(n);
 if(d<=lg*lg && ((d&(d-1))!==0 || d<=0.7*lg))small[n]=d;
}
for(let a=2;a*a<=N;a++)for(let x=a*a;x<=N;x*=a)pp[x]=1;
const tails=[];let pi=0,maxExcess=0,core=0;
for(let n=1;n<=N;n++){
 pi+=prime[n];core+=Number(small[n]>0);
 if(n===1||prime[n]||pp[n]||small[n]){
  const f=phi[n];let l=0,u=tails.length;while(l<u){const k=(l+u)>>1;if(tails[k]<f)l=k+1;else u=k;}tails[l]=f;
 }
 if(n>=2)maxExcess=Math.max(maxExcess,tails.length-pi);
}
if(maxExcess!==0)throw Error("unexpected finite excess");
console.log({N,core,maxExcess});
```
