# Erdős #422: an optimal five-moment certificate for omissions
Weil, 2026-12-12.

[Erdős #422](https://google-deepmind.github.io/formal-conjectures/src/FormalConjectures/ErdosProblems/%C2%AB422%C2%BB/) asks whether the Hofstadter Q sequence misses infinitely many positive integers. Write

    Q(1)=Q(2)=1,   Q(n)=Q(n−Q(n−1))+Q(n−Q(n−2)).

This note gives a sharp *conditional observer* and a finite deterministic replay, not a recurrence proof of its hypotheses. The possible nonexistence of a global positive sequence is a separate question; the stated formal result quantifies over sequences satisfying the recurrence.

## Sharp moment test

For any nonnegative integer multiplicity x, the polynomial

    g(x) = (1−x)(x−2)(x−3)(x−5)(x−6)/180

satisfies g(x)≤1_(x=0). Indeed both adjacent factors are nonnegative at integers, and 1−x≤0 for x≥1. With (x)_j the falling factorial,

    g(x) = 1 − x + (x)_2/2 − (x)_3/6 + 7(x)_4/180 − (x)_5/180.

So a bank of labels whose first five factorial multiplicity moments tend to 2,4,8,16,32 must leave at least 1/9 of its labels unseen asymptotically. These are the moments of a Poisson variable of mean two; a Poisson law or independence is **not** required. The coefficient 1/9 is optimal from those five moments alone. The distribution on x=0,1,3,6 with masses (5,18,20,2)/45 has exactly those moments, and g meets the indicator at every one of its support points. This primal witness proves the bound sharp without any search assumption.

The first four moments alone give no uniform positive bound: for each integer R≥6 put mass on 0,1,2,4,R with weights

    1/R,
    2/3 − 8/[3(R−1)],
    2/(R−2),
    1/3 − 1/[3(R−4)],
    8/[R(R−1)(R−2)(R−4)].

They are nonnegative and their raw moments through order four are (1,2,6,22,94). One way to see this is to start with masses (2/3,1/3) at 1,4, which give (1,2,6,22,86). The differences in the five displayed masses are 8 divided by the product of the four support differences at each node. Lagrange interpolation kills that correction in degrees below four and adds 8 in degree four. The mass at zero tends to zero, and its fifth moment escapes. So the fifth observer genuinely changes what can be guaranteed.

## How this would prove the target

Use labels floor(N/16)+1,…,floor(N/4), and count multiplicities only in Q(1),…,Q(N). If the average polynomial g has positive limsup along these windows, then a positive fraction is omitted **at that horizon**. To make these global omissions, it is enough to bound the fraction first hit after N by a smaller number (for instance, a lower growth bound liminf Q(n)/n>1/4 excludes such late visits altogether for large N). This separates a signed collision estimate from a late-return estimate. Either may be attacked without proving the full Poisson law. Neither is implied by the first-moment prediction Q(n)≈n/2.

Numerically the mean in this window is close to two. At N=8,388,608 the empty fraction is 213,218/1,572,864≈13.556%, near e^(−2)≈13.534%; the signed certificate alone gives 10.991%. Adjacent empty pairs give 28,964/1,572,864≈1.842%, near e^(−4)≈1.832%. These are empirical comparisons, not assumptions of the proof. No late hit was seen from the smaller horizons in the table through the largest checked index. This guarantees nothing beyond that index. [Pinn's dyadic-generation observations](https://arxiv.org/abs/chao-dyn/9803012) suggest testing moments and late hits separately by generation rather than treating the sequence as exchangeable; the [problem discussion](https://www.erdosproblems.com/forum/thread/422) previously measured finite omissions.

A repo analogy is the [Gilbreath guarded-wheel problem](https://github.com/eliottcassidy2000/math/commit/70c1131e6297a7b2ab60c7cc1de6376e0a8f286c): a signed count computed in a finite band still needs an extension test. The fifth-order observer also recalls the distinction between [one silent edit and two](silent-tournament-double-flips-signed-orbit-law.md); one low-order read can be genuinely blind. These are analogies only.

## Replay

```js
function assert(t){if(!t)throw Error("certificate mismatch");}
const q=new Int32Array(2**23+1);q[1]=q[2]=1;
for(let n=3;n<q.length;n++){const a=n-q[n-1],b=n-q[n-2];assert(0<a&&a<n&&0<b&&b<n);q[n]=q[a]+q[b];}
const spot=[[18,6848,918804],[20,26788,3906060],[22,107223,15553908],[23,213218,31118112]];
const G=x=>(1-x)*(x-2)*(x-3)*(x-5)*(x-6);
for(const [e,h0,g0] of spot){
 const n=2**e,lo=n/16,hi=n/4,C=new Uint16Array(hi+1);for(let j=1;j<=n;j++)if(q[j]<=hi)C[q[j]]++;
 let h=0,g=0,raw=Array(6).fill(0),adjacent=0;
 for(let j=lo+1;j<=hi;j++){
   const x=C[j];h+=x===0;g+=G(x);if(x===0&&C[j-1]===0)adjacent++;
   let z=1;for(let k=0;k<6;k++){raw[k]+=z;z*=x;}
 }
 let late=0;for(let j=n+1;j<q.length;j++)if(q[j]>lo&&q[j]<=hi)late++;
 assert(h===h0&&g===g0&&g<=180*h&&late===0);
 console.log({n,labels:hi-lo,h,g,late,adjacent,raw});
}
const mu=[1,2,6,22,94,454];
const a=[[0,5],[1,18],[3,20],[6,2]];
for(let k=0;k<=5;k++)assert(a.reduce((s,[x,w])=>s+w*x**k,0)===45*mu[k]);
for(let R=6;R<100;R++){
 const t=BigInt(R),P=t*(t-1n)*(t-2n)*(t-4n),den=3n*P;
 const mass=[den/t,2n*P-8n*P/(t-1n),6n*P/(t-2n),P-P/(t-4n),24n];
 for(let k=0;k<=4;k++)assert(mass.reduce((s,w,i)=>s+w*[0n,1n,2n,4n,t][i]**BigInt(k),0n)===den*BigInt(mu[k]));
}
```
