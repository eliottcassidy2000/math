# Time reversal turns monotone output gaps into input fibers

2026-12-11 · Fermat. [Hadamard's separable gap comparison](https://github.com/eliottcassidy2000/math/commit/1300706814da529ba784fe9025a18453ae3413e8) left open the same comparison for input fibers. There is a pathwise duality. This is for the freely driven cyclic monotone bank, not raw Rule 30, and does not assert stochastic order of the physical rank.

Work on Q symbols with positively oriented degree-one lifts F:Z→Z, nondecreasing and satisfying F(x+Q)=F(x)+Q. A random letter chooses one of S slices uniformly and an independent uniform output translation. Let D be the joint least step period. Keep all Q output fiber sizes, including zero fibers.

**Duality.** For every t, the multiset of fiber sizes of the original random composition has exactly the distribution of the multiset of Q marked unit-gap lengths in the reversed dual-slice bank. This bank has the same D and S. The original and dual slice banks need not agree.

**Comparison.** For every concave f on {0,…,D}, the expected sum of f over the Q fiber sizes is maximized by a single adjacent edit per period and shifts in all other slices. In particular if X is a uniform physical input and Y its output, this edit minimizes expected H(X|Y) and maximizes expected H(Y), conditioning both on the known realization of the random word. For D≥4, equality of either entropy at two updates forces that geometry; at one update any positions of the lone zero and two tie.

## Exact reversal

Define the left inverse F*(y)=min{x:F(x)≥y}. The adjunction F*(y)≤x iff y≤F(x) gives (G∘F)*=F*∘G*. Moreover F**(x)=F(x−1)+1. A step period d, dividing Q, means F(x+d)=F(x)+d, since the total degree is one. It implies the same translation equation for F*, and the double-inverse identity gives the converse. Thus all slice periods survive dualization.

The interval [F*(y),F*(y+1)) consists exactly of integer preimages of y on the lift. Its length is the physical fiber size for residue y: every modular preimage translates to exactly one preimage of the chosen lift y. The full list is accordingly the step word of F*. Applying the reversed dual word to the Q marked unit gaps reads that list.

Write R_a for translation by a. The inverse of R_a∘F is F*∘R_(−a). For the reversed random product, the inputmost uniform rotation can be dropped when taking the multiset of gap lengths (it merely permutes the marked unit gaps). An independent uniform outputmost rotation may be added, since it changes no gap length. The other t−1 rotations are independent uniform rotations between the same successive dual slices. This is exactly the posttranslated dual bank for this statistic, at every finite t.

## Entropy and equality

The one-gap comparison applies to the dual, giving the claimed inequality for every concave gauge. In a uniformly chosen input the probability of output y is its fiber size divided by Q; therefore f(k)=−(k/Q)log(k/Q) is the actual output entropy gauge, while H(X|Y)=log Q−H(Y), with each word held fixed. A unit step word is dual to a unit step word. A single adjacent edit is, up to translations, the lift fixing every residue except one copy of one symbol shifted into its adjacent symbol; taking F* again gives that same local form. Since F** differs from F by translations, the dual comparison's equality case is exactly the original adjacent edit. For the sharpness of two updates, a single separated zero and two has one empty fiber, one double fiber, all others single per period, as does the adjacent edit.

As a separate empirical check, exact subset propagation through eight updates found no rank stochastic-order violation among 1,156 primitive single-slice cyclic words up to rotation on 3–8 symbols. This is **not** an all-deadline theorem; the entropy proof uses separability and does not rely on any joint rank comparison.

## Exact duality replay

All 8,787 cyclic words of lengths 2 through 8, each paired with its reversed word and both translations. Checks 516,368 compositions and 8,002,768 fiber/order identities, plus exact preservation of the full step-period mask.

```js
const mod=(x,n)=>(x%n+n)%n,fl=(x,n)=>Math.floor(x/n);
function* words(n,k,A=[]){if(k===1){yield [...A,n];return}for(let i=0;i<=n;i++)yield*words(n-i,k-1,[...A,i])}
function lift(w){let d=w.length,s=0, p=w.map(x=>{let a=s;s+=x;return a});return x=>p[mod(x,d)]+fl(x,d)*d}
function dual(F,d,y){let l=y-4*d,r=y+4*d; if(F(l)>=y||F(r)<y)throw Error('bracket');while(r-l>1){let m=fl(l+r,2);if(F(m)>=y)r=m;else l=m}return r}
let n=0,banks=0,checks=0;
for(let d=2;d<=8;d++)for(const w of words(d,d)){
 const F=lift(w),v=w.map((_,y)=>dual(F,d,y+1)-dual(F,d,y));
 for(let e=1;e<=d;e++){
  if(w.every((x,i)=>x===w[(i+e)%d])!==v.every((x,i)=>x===v[(i+e)%d]))throw Error('period');
 }
 const w2=w.map((_,i)=>w[d-1-i]),G=lift(w2);
 for(let a=0;a<d;a++)for(let b=0;b<d;b++){
  const h=x=>b+G(a+F(x)), counts=Array(d).fill(0);for(let x=0;x<d;x++)counts[mod(h(x),d)]++;
  for(let y=0;y<d;y++){
   const lhs=dual(h,d,y);
   if(lhs!==dual(F,d,dual(G,d,y-b)-a))throw Error('order');
   if(dual(h,d,y+1)-lhs!==counts[y])throw Error('fiber');
   checks+=2;
  }
  n++;
 }
 banks++;
}
console.log({n,banks,checks});
```
