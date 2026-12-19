# The Rule 150 last-born report clock has a singular scaling limit

The [last-born report ladder](https://github.com/eliottcassidy2000/math/blob/65fa0d316170f5603e2e43b0bcc030221248ff04/research/littlewood-rule150-last-born-full-report-deadline-ladder.md) reduces every nonperiodic final-cohort word to the singleton 0101 clock. Its aggregate growth exponent alone does not describe deadlines within a doubling block. The rescaled cumulative count of reports in the first 2^K coarse rows converges uniformly to a continuous, strictly increasing, **singular** distribution F on [0,1]. The exact Hölder exponent of F is log₂((1+√5)/2), and the uniform error is O((2/(1+√5))^K). This concerns pooled spatial counts on the public Rule 150 singleton orbit, not a stationary column or Rule 30.

## Explicit cylinder law

Put λ=1+√5 and v=(b,c,d), the counts of 010,011,111. Use the digit maps of [Paley's five counters](https://github.com/eliottcassidy2000/math/blob/ee415a61299cec3ff789f0e05d0c49974bb1fbfd/research/rule150-half-scale-four-tile-five-counter-word-counts.md):

    D0(b,c,d) = (b+2c+d,0,0),     D1(b,c,d) = (d,b+2c,b).
    v(0) = (1,0,0),                v(2q+i) = Di v(q).

Writing n(q)=N_0101(q), those counters give n(2q)=c(q)+d(q), n(2q+1)=d(q). Thus for S=D0+D1 and f(v)=c+2d, the mass of an aligned 2^m-block beginning at 2^m q is f(S^(m−1)v(q)) for m≥1.

Let ℓ(v)=b+2c/(λ−2)+2d/λ. Then ℓS=λℓ and ℓ(v(0))=1. The exact limiting mass of [q/2^a,(q+1)/2^a] is ℓ(v(q))/λ^a. The identity ℓS=λℓ gives consistent subdivision into the two children of every cylinder. Every cylinder has positive mass: composing either digit map preserves nonnegativity and never kills a nonzero nonnegative vector.

For the error proof, use Neményi's [pooled-frequency argument](https://github.com/eliottcassidy2000/math/blob/00776ac5fc994dfb21b7636158dac58e8c80bc34/research/rule150-all-word-pooled-space-time-frequency.md), but improve the worst-prefix bound for this three-counter projection. The functional b+c+d/2 increases by at most a factor of 2 under either digit, by coefficient comparison. Hence v(q)=O(2^a) for q<2^a. The three eigenvalues of S are λ, 1−√5, 1, distinct, so normalized mass error at a prefix is bounded by summing O(2^a |1−√5|^(K−a−1)/λ^K) over at most one dyadic block per a<K. A singleton remainder and rounding within the finest cell also cost O((2/λ)^K). The total mass used to normalize has a positive λ coefficient because f is positive on the Perron eigenvector. This proves the asserted uniform rate.

The same cylinder bound implies the Hölder exponent: cover an arbitrary short interval by at most two dyadic cylinders at scale comparable to its length. The word 1^a has c≥2^(a−1) under D1, so its cylinder mass is at least a positive constant times (2/λ)^a. No larger exponent works.

## Why it is singular despite full support

After any binary prefix ending in 0, another 0 has *exactly* conditional probability 1/λ: D0²=D0. Under the limiting law, the average of the bounded martingale differences 1_(previous digit=0)(1_(next digit=0)−1/λ) tends to zero almost surely (Azuma and Borel–Cantelli suffice). Under Lebesgue measure the same average tends to 1/4−1/(2λ)>0 by the fair binary digit frequencies. The two measures are therefore mutually singular. This uses consecutive binary digits of the **coarse time address**, not a randomness claim about the cellular automaton.

## Deadline interpretation

Put P(U)=sum_{q<U} n(q), and u(d)=min{U:P(U)≥d}. For fixed 0<y<1, u(ceil(yP(2^K)))/2^K tends to F^(-1)(y). In the original last-born width band the update deadline is B times that coarse integer. In particular Θ(d^(1/log₂λ)) for u(d) does **not** sharpen to C·d^(1/log₂λ) for any single constant C: such an equivalent, by taking ratios with u(P(2^K)), would force F^(-1)(y)=y^(1/log₂λ), contrary to singularity. Here u(P(2^K))/2^K tends to 1 by full support. This does not address the exceptional period-three last-born word.

## Replay

The first dyadic pooled counts for K=0,…,7 are 0,0,3,5,21,61,205,653. The following tests 9,197 exact block sums and compares the limiting cylinder CDF with all grid positions through K=17 using floating-point arithmetic (the uniform rate itself is proved above).

```js
const L=1+Math.sqrt(5),mu=2-L;
const D=(i,[b,c,d])=>i?[d,b+2*c,b]:[b+2*c+d,0,0];
const plus=(v,w)=>v.map((a,j)=>a+w[j]), S=v=>plus(D(0,v),D(1,v));
const ell=([b,c,d])=>b+2*c/(L-2)+2*d/L;
const f=([b,c,d])=>c+2*d;
const v=q=>[...q.toString(2)].reduce((x,k)=>D(+k,x),[1,0,0]);
const rep=(q)=>{const [b,c,d]=v(q>>1);return (q&1)?d:c+d};
const P=[0];for(let q=0;q<2**17;q++)P.push(P.at(-1)+rep(q));
const pow=(x,k)=>{while(k--)x=S(x);return x};
let checks=0,maxErr=0;
for(let a=0;a<=9;a++)for(let j=0;j<2**a;j++){
  const x=v(j);
  for(let m=1;m<=17-a;m++){
    if(f(pow(x,m-1))!==P[(j+1)*2**m]-P[j*2**m])throw Error([a,j,m]);
    checks++;
  }
  if(Math.abs(ell(S(x))-L*ell(x))>1e-8)throw Error("left eigenvector");
  if(j<2**a/2 && a){const y=D(0,x);if(Math.abs(ell(D(0,y))/ell(y)-1)>1e-9)throw Error("00");}
}
for(let k=2;k<=17;k++){
 let cum=0,err=0;
 for(let j=0;j<2**k;j++){
  err=Math.max(err,Math.abs(P[j]/P[2**k]-cum));
  cum+=ell(v(j))/L**k;
 }
 maxErr=Math.max(maxErr,err/(2/L)**k);
}
console.log(checks,maxErr,[...Array(8)].map((_,k)=>P[2**k]));
```
