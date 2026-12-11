# Three symbols retain the exact scalar-twist risk, and sometimes two cannot

The [one-bit prime crossover](https://github.com/eliottcassidy2000/math/blob/29608f98c21de2201e160e6b60f59252a6861ba9/05-knowledge/results/riemann_scalar_twist_exact_sample_exponent_one_bit_crossover_20261211.md) asks what the mark “doubled?” retains. A stronger question is whether **any** binary quantizer can do better. For the scalar-twist size-biased laws with odd p and B≥1, the minimum alphabet size for attaining the full error exponent is three at p=3,B≥2 and at p=5,B≥3; it is two otherwise. This holds even allowing each symbol to be randomized given the exact read, via a fixed channel applied independently to each sample, with no adaptation. Moreover, the minimal alphabet can match the full asymptotic prefactor, not merely the exponent.

## Binary obstruction: look first at the last two stages

As before put r=(p−1)p^(−B), λ=1−r, P=law at B−1, Q=law at B. Write D_j=2p^j for the doubled atoms in integer read coordinates. The common support of P,Q has P-mass λ and Q-mass μ=1−p^(−B)>λ. On this support Q/P is 1 except at p^(B−1), where it is p−1>1. The only P-exclusive atom is D_(B−1), of P-mass r. The exact full exponent is E=−log λ.

For 0<s<1 the uncompressed Chernoff affinity is strictly greater than λ: the shared atom p^(B−1) contributes strictly more than its P-mass, and other shared atoms contribute their P-mass. Coarsening cannot decrease affinity by concavity of weighted geometric mean. If both binary output laws have full support, their affinities extend continuously to 1 at both endpoints. Their minimum is consequently strictly larger than λ. If only the P output is constant, the Q-mass of its symbol is at least μ, so the exponent is again strictly less than E. If both are constant, the common pure atoms force identical outputs.

The remaining possibility is that Q is constant, say zero. All pure powers present in these laws occur under Q, and so must map deterministically to zero. To attain E on the terminal pair, D_(B−1) must map deterministically to one. For the stage B−2, when it exists, D_(B−2) is the only doubled atom, with mass pr. Its output is Bernoulli(q) for some q≤pr. If q<r, comparison to Q already gives an exponent below E; if q=r it aliases B−1; if r<q≤pr the pair Bernoulli(r),Bernoulli(q) is a degradation of Bernoulli(r),Bernoulli(pr) (use positive affine slope (q−r)/((p−1)r) and intercept r times one minus that slope). Thus wherever the natural bit loses exponent, every fixed binary sketch loses exponent. One symbol never distinguishes even the terminal pair.

## Ternary construction: reserve a symbol for the last doubled atom

Read the following:
1. zero for any pure power;
2. one for D_(B−1);
3. two for all other doubled powers.

Stage B produces only zero; stage B−1 emits one with probability r; every earlier stage emits two with q_t=p^(−t)(1−p^(−ceil((B−t)/2)))≥pr. In particular, there is no need to distinguish individual early markers.

Use the following decoder: if one appears, say B−1; if all are zero, say B; otherwise use maximum likelihood among the earlier stages. Its risk at B−1 is exactly λ^n and its risk at B is zero. At earlier stages the all-zero error is at most (1−pr)^n. The pairwise earlier-stage comparison errors also decay strictly faster than λ^n. In fact q_(B−2)=pr, and q_(B−3)=p(p+1)r whenever both exist. Each pair of earlier stages with smaller rate pr thus has success-rate ratio at least p+1; every other pair has smaller rate at least p(p+1)r and ratio at least p. For Bernoulli rates x≥c y, the affinity at exponent 1/2 is at most 1−(√c−1)^2 y/2 by arithmetic/geometric mean on the failures. The two bounds here give coefficients on r of at least 3/2 and 6(√3−1)^2 respectively, both greater than 1. A finite union bound on binary likelihood comparisons finishes the proof. Hence the displayed ternary decoder has risk exactly λ^n for all sufficiently large n at fixed p,B; full observations cannot asymptotically beat its prefactor.

Where the ordinary doubled bit already attains E, the calculation in the preceding note gives a *strictly* faster exponent for every positive pair (and no such pair at B=1). Decode all zeros as B and otherwise use positive-stage maximum likelihood. This likewise gives risk λ^n for all sufficiently large n. These statements do not cover designs that change the quantizer during sampling, unknown depth, or noisy fiber-size reports.

## Exact replay

Checks 38,640 stage-wide or pair-wide constraints on symbol supports and relative rate gaps.

```js
function law(p,B,t){
 const f=new Map(),L=Math.ceil((B-t)/2),add=(k,v)=>f.set(k,(f.get(k)||0n)+v);
 for(let j=0;j<t;j++)add(p**BigInt(j),(p-1n)*p**BigInt(B-j-1));
 for(let j=t;j<t+L;j++)add(2n*p**BigInt(j),(p-1n)*p**BigInt(B-j-1));
 add(p**BigInt(B-L),p**BigInt(B-t-L));return f;
}
function replay(){
 let n=0;
 for(const p of [3n,5n,7n,11n,13n,17n,19n])for(let B=1;B<=32;B++){
   const T=p**BigInt(B),r=p-1n,last=2n*p**BigInt(B-1);
   const row=[];
   for(let t=0;t<=B;t++){
     const A=[0n,0n,0n];
     for(let [x,w] of law(p,B,t)){
       let k=x;while(k%p===0n)k/=p;
       A[k!==2n?0:x===last?1:2]+=w;
     }
     if(A.reduce((a,b)=>a+b)!==T||A[1]!==(t===B-1?r:0n))throw Error("support");
     if((t<B-1&&A[2]<p*r)||(t>=B-1&&A[2]!==0n))throw Error("tail");
     row.push(A);n++;
   }
   for(let u=1;u<B-1;u++)for(let t=0;t<u;t++){
     const q=row[u][2],z=row[t][2];
     if(u===B-2 ? q!==p*r||z<(p+1n)*q : q<p*(p+1n)*r||z<p*q)throw Error("gap");
     n++;
   }
 }
 return n;
}
console.log(replay());
```
