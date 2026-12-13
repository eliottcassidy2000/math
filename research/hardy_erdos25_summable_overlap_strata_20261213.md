# Erdős #25: summable overlap budgets instead of a uniform cap

For each delayed congruence rule, only compatible gcds matter in the [marked-face theorem](https://github.com/eliottcassidy2000/math/blob/02e77981f87c4c84de3165a8813426a22503ec6b/05-knowledge/results/erdos25_compatible_gcd_diversity_density_erdos_20261213.md). A uniform diversity bound on the whole system is not necessary: it can be traded for summable exposure in strata. This gives a restricted result toward [Erdős #25](https://www.erdosproblems.com/25), not the unrestricted conjecture.

## Statement

Keep distinct positive moduli m_i, residues a_i mod m_i, and arbitrary activation thresholds T_i≥m_i. Partition the rules into countably many strata I_s (the conclusion also holds for covers with repeats removed). In each stratum bound the compatible-gcd diversity **within that stratum**, including the self face, by an integer F_s. Write β_s for the unconditional profinite Haar mass of the undelayed union of that stratum. Assume
```
sum_s F_s β_s < infinity.
```
Then the survivor set's logarithmic density exists and equals the full undelayed Haar survivor mass. For natural density it suffices that the physical moduli **of each stratum** have natural density zero; the proof does not assume sparsity of the global set of moduli. Cross-stratum compatible gcd diversity is not charged. We need neither disjoint supports nor an ordering by the size of the moduli.

## Uniform finite exposure, then exhaustion

For one stratum work with no initial conditioning (prefix modulus P=1). At cutoff X, only rules with m_i≤X can be activated, hence there are finitely many. Assign each hit integer to a single rule. Mark only compatible gcd faces arising within that finite family and include self faces. Normalize the incident mass S_A of a face A of modulus d_A either by X (counting) or H_X (harmonic weights). As in the marked-face proof, if α is the mass of the hits and β the Haar union of the finite family,
```
α² ≤ β sum_A d_A S_A²,    sum_A S_A ≤ F_s α.
```
Here d_A≤X. In the counting version one arithmetic progression at step d_A gives d_A S_A≤1+d_A/X≤2. In the harmonic version its first assigned term is at least d_A (by activation), and every later term can be bounded by the reciprocal of a positive multiple of d_A. Thus d_A S_A≤1+1/H_X≤2. It follows that **either** tail exposure from the stratum is at most 2F_sβ_s, uniformly in X. In fact the corresponding single-stratum factors can be kept as 1+max_activated_modulus/X and 1+1/H_X.

Now take the first K strata. Their union has a finite compatible-gcd bound **within each**, but need not have one after merging. Instead, use finite-rule approximations separately. Each individual stratum has logarithmic density equal to its own Haar value by the marked-face theorem. Therefore the mass of its undelayed measure not covered by a finite prefix is also the limiting activated leakage outside that prefix (the activated prefix is a subset with known density). Applying the union bound to these K leakages proves that the union of the first K strata has density equal to its Haar union. The same reasoning applies to natural density if each individual stratum's moduli are sparse, by the natural-density case of the source theorem. The remaining infinitely many strata cost at most 2 times the tail of the summable budget, uniformly in X; their Haar leakage is at most the unweighted β tail. Let K grow. Complements give the stated survivor theorem.

## A concrete unbounded-diversity example with divergent reciprocal sum

For each s≥0 put the s-th stratum on the shell v₂(n)=s. For each t=1,…,s+1 take an infinite pool of distinct primes ℓ, disjoint from every other pool and from 2,3, with divergent reciprocal sum. Such countably many pools can be allocated by repeatedly giving each of the first finitely many pools a fresh block of harmonic prime mass at least one. Use moduli 2^(s+1)·3^t·ℓ, and take the residue specified by v₂(n)=s and n divisible by 3^tℓ. No one of these progressions contains another: each has its own private prime. For a rule at level t, the compatible gcds within the stratum are its self modulus and the divisors 2^(s+1)·3^j with j≤t, so F_s=s+2 is attained. Between shells no pair is compatible. The full reciprocal-modulus sum diverges even in one pool. Yet β_s=2^(−s−1)/3: the t=1 pool covers the shell's multiples of 3 up to a Haar-null set by its independent divergent prime tests, and higher t adds nothing beyond that set. Thus sum_s F_sβ_s=1 and the survivor Haar mass is 2/3. Every stratum is physically sparse (finitely many fixed multiples of prime pools), so both densities exist for any allowed delays. This example shows the hypotheses can accommodate unbounded diversity and divergent reciprocal sum simultaneously; it is not a claim of separation from all other thin-core methods.

The 14,229 finite replay cases verify the exposure bounds against both direct counts and direct harmonic sums, not the limiting theorem.

```js
const gcd=(a,b)=>b?gcd(b,a%b):a,lcm=(a,b)=>a*b/gcd(a,b);
const H=[0];for(let i=1;i<=160;i++)H.push(H[i-1]+1/i);
const mods=[2,3,4,5,6,7,8,10,12,14,15,20];
let count=0, seed=1785;
function rnd(k){seed=(1664525*seed+1013904223)>>>0;return seed%k;}
for(let u=0;u<16000;u++){
 const m=mods.slice(), A=[];
 for(let j=0;j<1+(u%5);j++){
   const t=m.splice(rnd(m.length),1)[0];A.push([t,rnd(t),t+rnd(40)]);
 }
 const X=1+rnd(160),B=A.filter(([m,a,T])=>T<=X);
 if(!B.length)continue;
 const q=B.reduce((z,[m])=>lcm(z,m),1);
 let area=0;for(let n=0;n<q;n++)if(B.some(([m,a])=>n%m===a))area++;
 const F=Math.max(...B.map(([m,a])=>new Set(B.flatMap(([k,b])=>{const d=gcd(m,k);return a%d===b%d?[d]:[]})).size));
 let c=0,h=0;
 for(let n=1;n<=X;n++)if(B.some(([m,a,T])=>n>=T&&n%m===a)){c++;h+=1/n;}
 const beta=area/q,M=Math.max(...B.map(([m])=>m));
 if(c/X>(1+M/X)*F*beta+1e-10||h/H[X]>(1+1/H[X])*F*beta+1e-10)throw Error([A,X,B]);
 count++;
}
console.log(count);
```
