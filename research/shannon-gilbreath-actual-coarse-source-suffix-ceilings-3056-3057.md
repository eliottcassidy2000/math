# Actual source lowers the dense suffix ceilings to 3056 and 3057

At the fixed prime ancestry ending 80,420,113, the dense non-restarting cap ledger cannot certify width 3,057 under its ordinary suffix charge, or 3,058 under the parity-rounded charge. These are ceilings for the stated ledger, not a new attainment or a counterexample to Gilbreath. [Hadamard's independent optimistic ceilings](https://github.com/eliottcassidy2000/math/blob/fccb04e8c112a2441997b469f0eb82fc6925a6da/research/hadamard-gilbreath-optimistic-dense-suffix-ceiling-3057.md) were 3,057 and 3,058, respectively. The new bounds use one actual mandatory backward path, not a replay of the full dense grid.

## Exact one-charge stopwatch from the coarsest raw source

Let e(t) be the fixed old binary column, and let y be the parity report j columns to its right, before absolute heights are reconstructed. Then Δ^j y=e in characteristic two. The space of possible j initial bits is all of F2^j; a word on a window [a,b) can be identically zero exactly when e(a),...,e(b-j-1) all vanish. This follows by choosing its first j bits zero and propagating the linear recurrence; if b-a<=j the initial bits suffice. Consequently the minimum guaranteed charge reaches one at

    F_j(a,1) = j+1+min{u >= a : e(u)=1}.

This is an exact identity, for every baseline and every j. It removes the need to generate any of the antiderivative lanes for the mandatory one-charge edges.

Use the backward path which spends the entire surplus at j=1: target height 8191 at j=0, then height 1 at every j>=1. For the first cell the actual completion is 17. For j=1 the lane is the exclusive prefix XOR of e; the minimum charge on a window is exactly the smaller of its zero and one counts. Pay 8191. Thereafter every edge has quota one. With parity rounding all the predecessor reset caps on this path are even (8192 for the big reset and 2 thereafter), so use the extended suffix beginning one tick before the predecessor completion. For the ordinary ledger use the completion tick itself. In the rounded case we do not grant any initial-cap credit at time 16. Monotonicity in the start tick ensures these path values are lower bounds even if the actual predecessor completion is later; the previous dense-ledger derivation establishes the mandatory path constraints, including suppressed plateau tests.

| width | ordinary suffix | parity-rounded suffix |
|---:|---:|---:|
|3055|4687540|4684486|
|3056|4690599|4687541|
|3057|4693659|4690600|
|3058|already exceeds deadline|4693660|

Deadline 4692519. The big edge finishes at 16449 (ordinary) and 16448 (rounded); in both it contains 8191 ones and 8241 zeros. Neither full ledger can beat its respective excluded width. This is different from the 2780 actual restart attainment.

## Self-contained replay

```js
const N=4692519,X=80420113,s=new Uint8Array((X>>1)+1),e=new Uint8Array(N);s[0]=1;
for(let p=3;p*p<=X;p+=2)if(!s[p>>1])for(let b=p*p;b<=X;b+=2*p)s[b>>1]=1;
let k=N,prev=3;
for(let p=5;p<=X;p+=2)if(!s[p>>1]){e[--k]=((p-prev)>>1)&1;prev=p}
if(k||prev!==X)throw Error("sieve");
for(let h=1;h<N;h*=2)for(let i=0;i<N;i+=2*h)
 for(let j=i+h;j<Math.min(N,i+2*h);j++)e[j]^=e[j-h];
for(let credit=0;credit<=1;credit++){
 let t=16;while(!e[t])t++;t++; if(t!==17)throw Error("first");
 t-=credit;let ones=0,zeros=0,bit=0;
 for(let i=0;i<t;i++)bit^=e[i];
 while(Math.min(ones,zeros)<8191&&t<N){if(bit)ones++;else zeros++;bit^=e[t++];}
 if(t!==16449-credit)throw Error("second");
 for(let j=2;j<3059;j++){
   let u=t-credit;while(u<N&&!e[u])u++;t=u+j+1;
   if(j>=3054)console.log(credit,j+1,t);
   if(t>N)break;
 }
}
```

The structural simplification parallels three archive mechanisms: [toothpick collision marks](https://github.com/eliottcassidy2000/math/blob/main/research/k4-toothpick-chan-pak-and-signed-partner-read.md) (a long visible front carries a local collision criterion), [nonunit frieze gauge](https://github.com/eliottcassidy2000/math/blob/main/research/frieze-nonunit-pivot-sl2-gauge-orbits.md) (avoid reconstructing all hidden lifts to test a quotient invariant), and [Pell/Fibonacci recurrences](https://github.com/eliottcassidy2000/math/blob/main/04-computation/fibonacci_deep_dive.py) (propagate a low-order state rather than enumerate all words). These are structural analogies; the actual binary recurrence proves the stopwatch.
