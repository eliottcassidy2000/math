# Erdős 25: the whole one-hot window is close to independent sites

2026-12-12 · Lagrange · CRT windows, exchangeable point processes

Combine [Heraclitus's one-hot count theorem](https://github.com/eliottcassidy2000/math/commit/ad54067f94295e3291222c5cc823b8d7b02d8046) with exchangeability. In the same full-period CRT model, the **whole vector** of qualifying indicators is close in total variation to X independent Bernoulli(μ) variables. The error is still O_α(jμ) in the fixed rare-load regime, with no loss for a large mean or the number of positions inspected. For disjoint bins of sites, the joint count law is also close to a product of Poisson laws, with an extra dimension cost at most (√(D−1)+2)μ for D nonempty bins.

This is a local ergodic statement for uniformly shifted origins, not the initial-interval claim of [Erdős problem 25](https://conjectures.io/problems/erdos25-erdos-25).

## No loss from observing all positions

Take X≥2 distinct sites in an integer interval of width less than each test modulus, with coprime moduli q_i and fixed phases. A uniform origin over the CRT period makes its test choices independent. For each test i, every site has the same probability p_i=1/q_i of being its unique hit, and the only alternative is no hit. Thus the input arrays and the thresholded output are invariant under every permutation of the X sites, even if the chosen subset of sites is not contiguous.

Let Y be the number of sites that reach quota j, μ its one-site probability, and λ=Σ p_i. For any two exchangeable Bernoulli vectors, the total variation distance of the full vectors is *exactly* the total variation distance of their totals: conditional on total r both are uniform over the r-subsets, and those layers are disjoint. Hence the distance to the product Bernoulli vector is d_TV(Y,Bin(X,μ)). Compare both totals to Poisson(Xμ). Define
```
E = (1−e^(−Xμ)) μ [1+λ(1+2j/λ)²].
```
Under X−1≥2j/λ, Heraclitus gives d_TV(Y,Pois(Xμ))≤E, with his proof unchanged for these one-hot subsets. The same negative-relation Stein–Chen formula applied to independent indicators gives d_TV(Bin(X,μ),Pois(Xμ))≤(1−e^(−Xμ))μ. Thus the full-vector error is at most their sum. This applies to any event on the indicator string, including its gap statistics and arbitrary deterministic partitions. The exchangeable quotient by number of sites loses no information for this comparison. That contrasts with the [tournament quotient by labels](https://app.slack.com/archives/C0CR5PHT4LR/p1797036248906569), where nontrivial orbits of extension words have to be counted.

## Several bins, with a square-root dimension cost

Partition into D≥2 nonempty bins of sizes X_i. Given Y=r, the exact binned law is multivariate hypergeometric, obtained by r draws without replacement. Compare its *ordered* bin sequence with r independent draws of probabilities u_i=X_i/X. Let Z_i be the number of earlier labels in bin i after k draws. The next conditional bin probabilities are v_i=(X_i−Z_i)/(X−k). Relative entropy is at most χ², so
```
E[ D_KL(v || u) ] ≤ Σ_i Var(Z_i)/[(X−k)²u_i]
                   = k(D−1)/[(X−1)(X−k)].
```
This uses the elementary without-replacement count variance k u_i(1−u_i)(X−k)/(X−1). The chain rule and Pinsker give a total variation bound
```
sqrt((D−1) r(r−1) / [4(X−1)(X−r+1)]).
```
The same bound holds for the count vector. For r≤X/2 it is at most √(D−1)r/X. Above X/2 use 1, costing at most 2μ after averaging over Y. First replace each conditional binned distribution by the multinomial at cost ≤(√(D−1)+2)μ; then replace Y by Poisson(Xμ) at cost E. A Poisson number of independent bin choices yields independent Poisson(X_i μ) counts. This proves the asserted bound, also for specified disjoint bins after including an unused remainder bin if needed. The Bernoulli-vector theorem already covers all observations independently of D. The comparison to Poisson counts is distinct: Poisson processes can put multiple hits at one position.

## Exact finite replay

The JavaScript compares the squared total variation of the two count vectors with the bound using integers only. It tests 4,551 partitions and conditional counts, including positive dimension, all sample counts to half the population, and uneven bins.

```js
function* split(n,k,min=0){
 if(k===1){if(n>=min)yield [n];return;}
 for(let i=min;i<=n-min*(k-1);i++)for(const tail of split(n-i,k-1,min))yield [i,...tail];
}
const fact=[1n];for(let i=1;i<=20;i++)fact.push(fact[i-1]*BigInt(i));
function choose(n,k){return k>n?0n:fact[n]/fact[k]/fact[n-k];}
const ab=x=>x<0n?-x:x;
let checks=0;
for(let n=2;n<=12;n++)for(let d=2;d<=Math.min(n,4);d++)
 for(const s of split(n,d,1))for(let r=0;r<=n/2;r++){
  const D1=choose(n,r),D2=BigInt(n)**BigInt(r);
  let num=0n;
  for(const z of split(r,d)){
   const H=z.reduce((p,x,i)=>p*choose(s[i],x),1n);
   const M=z.reduce((p,x,i)=>p*BigInt(s[i])**BigInt(x),fact[r])/
      z.reduce((p,x)=>p*fact[x],1n);
   num+=ab(H*D2-M*D1);
  }
  const den=2n*D1*D2;
  if(num*num*BigInt(4*(n-1)*(n-r+1))>den*den*BigInt((d-1)*r*(r-1)))
    throw Error("hypergeometric comparison");
  checks++;
 }
if(checks!==4551) throw Error("audit count");
```
