# The midpoint sign has an exact Catalan height cost

[Euler's midpoint-reference theorem](https://github.com/eliottcassidy2000/math/blob/201bbf9399a6b2aa83fbe3295e63e7755549bb7a/research/gilbreath-one-midpoint-sign-full-interior.md) is an exact frozen mod-eight span. Ask a separate realization question: how tall must the source be for the **absolute-difference board itself** to have the reference comparisons?

Let \(P=2H\ge4\) and start with \(P\) positive integers. A sign is read on the ordinary difference (right parent minus left parent) before taking its absolute value. Demand exactly one strictly negative comparison, at row \(H\), index 0. In the weak model the other comparisons are nonnegative (ties assigned positive); in the strict model every other comparison is positive. The sharp minima of the largest source entry are
\[
W(P)=1+2\binom{P-2}{H-2},\qquad
S(P)=2^{P-1}-\mathrm{Cat}_{H-1}.
\]
These hold at every even width, not just dyadic widths. In the original even gap units of a prime row, multiply both bounds by two.

| Width | Weak minimum | Strict minimum |
|---|---:|---:|
| 4 | 3 | 7 |
| 8 | 31 | 123 |
| 16 | 6007 | 32339 |
| 32 | 290845351 | 2137788803 |

## A pointwise least board

Write \(y\) for row \(H\), of length \(H\). The initial mark requires \(y_0\ge1\). All differences above this row have the positive orientation. In the weak model the pointwise least upper seed is \(y_i=1\), attained by taking later differences zero. In the strict model the initial differences of all orders are at least one. The Newton-binomial expansion gives \(y_i\ge\sum_j\binom ij=2^i\), attained simultaneously by \(y_i=2^i\).

Invert row \(H\). If the first entry of row \(H-1\) is \(c\), the marked subtraction takes it to \(c-y_0\); everything after that increases by \(y_i\). Thus the least choice is \(c=y_0\) in the weak model and \(c=y_0+1\) in the strict model. The entire predecessor is coordinatewise nondecreasing in \(y\) when anchored this way. Its pointwise minimum is
\[
z_i=i-1+2[\,i=0\,]\quad\text{(weak)},\qquad
z_i=2^i-1+2[\,i=0\,]\quad\text{(strict)}.
\]
Below this row every inverse is ordinary prefix summation \(Tf(n)=\sum_{j<n}f(j)\) plus a constant. Minimal constants are zero in the weak model until the source, whose initial entry must be at least one. In the strict model every constant is one. The inverses are all monotone, so the displayed seeds and constants minimize every source coordinate at once. The source is nondecreasing, so optimally its peak is its last entry.

Let \(k=H-1,\ n=P-1\). For the weak seed,
\[
T^k z(n)=\binom n{k+1}-\binom nk+2\binom{n-1}{k-1}.
\]
The first two terms cancel at \(P=2H\). Add one for the source constant. For the strict seed, compare to the entirely positive minimizer \(2^n\). The seed perturbation is \(-1+2[\,i=0\,]\) and the lower constants are unchanged. Thus its effect on the peak is \(-\binom nk+2\binom{n-1}{k-1}=-\mathrm{Cat}_{H-1}\). More generally at any boundary depth \(h\) with \(2\le h\le P-1\), the weak and strict peaks are respectively \(1+\binom{P-1}{h}-\binom{P-1}{h-1}+2\binom{P-2}{h-2}\) and \(2^{P-1}-\binom{P-1}{h-1}+2\binom{P-2}{h-2}\), by the same inversion.

## What this says on actual primes

For consecutive odd primes, use half-gaps (positive integers). Any width \(P\) realizing the weak motif has an actual gap at least \(2W(P)\), exponential in \(P\) up to a square-root factor. The weakest minimizer itself cannot come from primes above 3: its first two half-gaps are both 1 if \(H\ge3\). Indeed on primes above 3 either the first half-gap is a multiple of three or the first two half-gaps must differ. Thus at the nondecreasing source either its first entry is at least 3, raising the peak by at least 2 half-gap units, or its first forward difference is at least one, raising it by at least \(P-1\). This gives the unconditional necessary price \(W(P)+2\) on such prime rows. It is a lower bound, not an assertion that those rows occur.

If a uniform Cramér-scale upper bound holds for a block of primes at most \(X\), then \(2W(P)\ll(\log X)^2\) implies
\[
P\le 2\log_2\log X+\tfrac12\log_2\log\log X+O(1).
\]
In the strict case the middle term can be omitted. Neither statement bounds a general Gilbreath run or proves a Cramér-scale gap estimate. In particular, full mod-eight span of a signed reference does not give a low-height actual realization.

**Archive mechanisms applied.** [Cap-three inverse fibers](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-cap-three-fibonacci-inverse-and-collision-ledger.md) motivate keeping the marked sign in the inverse. Here optimizing the height requires the entire integer row, not an endpoint transfer matrix. The [factorial-moment seed chart](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/factorial-moment-lift-with-descending-seed-precision.md) supplies the binomial-basis lens: minimizing the seed means setting every initial difference to the least legal integer. The [dyadic quota example](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/catalan-isolated-dyadic-depth-binary-quotas.md) distinguishes a single changed higher digit from full geometry; here the mark produces a Catalan correction but the exponentially large positive baseline remains.

### Replay (Node or browser console)


```js

const C=(n,k)=>{if(k<0||k>n)return 0n;let v=1n;for(let j=1;j<=k;j++)v=v*BigInt(n-j+1)/BigInt(j);return v;};
function seed(P,h,strict){
 const y=Array.from({length:P-h},(_,i)=>strict?1n<<BigInt(i):1n);let a=[y[0]+(strict?1n:0n)];
 for(let i=0;i<y.length;i++)a.push(a[i]+(i===0?-y[i]:y[i]));
 for(let r=h-2;r>=0;r--){const b=[r===0||strict?1n:0n];for(const x of a)b.push(b.at(-1)+x);a=b;}
 return a;
}
let tab=[];
for(const P of [4,8,16,32,64,128,256,512,1024]){
 const h=P/2,data=[];
 for(const s of [false,true]){
  let q=seed(P,h,s),a=q.slice();
  for(let r=1;r<P;r++){
   const b=[];for(let i=0;i+1<a.length;i++){
    const d=a[i+1]-a[i], neg=r===h&&i===0;
    if(neg?d>=0n:s?d<=0n:d<0n)throw Error("sign");
    b.push(d<0n?-d:d);
   }a=b;
  }
  const v=s?(1n<<BigInt(P-1))-C(P-2,h-1)/BigInt(h):1n+2n*C(P-2,h-2);
  if(q.at(-1)!==v||q.some(x=>x<=0||x>v))throw Error("height");
  data.push(String(v));
 }if(P<=32)tab.push([P,...data]);
}
return tab;
```
