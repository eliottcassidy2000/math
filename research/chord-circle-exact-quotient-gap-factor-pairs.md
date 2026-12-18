# Exact quotient precision for any odd chord page

The [sevenfold seam](./chord-circle-sevenfold-seam-exact-quotient-precision.md) gives a contiguous list of ambiguous quotient gaps at 7p. For any odd page M=4R±1, R≥2, the full list is instead a factor-pair set. Put K=R−2−floor(sqrt(2R−1)). Then the positive quotient gaps are exactly

    G = {wh/M : 1≤h<w, w+h≤K, M divides wh}.

This gives a finite test for any quotient modulus m: it separates all opposite-membership pairs if and only if no element of G is a multiple of m. Low binary bits require 1+max_(g in G) v₂(g), or zero bits when G is empty. In particular the smallest usable modulus need not exceed the largest quotient gap.

Use the same open wedge 0<y<x<R, x+y>R. On a common layer S=x+y, two gaps x−y have the same parity, so write them w−h,w+h. Their product difference is wh. Congruence modulo M forces M|wh and the quotient difference is wh/M. For v=w+h the largest allowable S is 2R−2−v. The outer point can be outside the circle only if (2R−2−v)²+v²>2R², exactly v≤K.

Conversely take any w,h in the formula and choose the smallest S of the parity of v strictly above sqrt(2R²−v²). It is at most 2R−2−v by the strict inequality. It is greater than R and v, so both points are in the open wedge. Rounding increases S² by at most 4√2 R+4, whereas replacing v by w−h decreases the squared-gap term by 4wh≥4M≥16R−4>4√2R+4. Thus the smaller-gap point is strictly inside, the larger outside. This proves the factor-pair rule without the prime-page assumption.

For example, on M=19·101=1919, R=480, the gaps are exactly 1–18 together with 20,21,22,24. The smallest separating modulus is **19**, despite the largest gap being 24. Five low bits are needed because gap 16 occurs. This separates the first usable modulus from the maximum gap and the largest dyadic valuation. At M=7·827 the formula recovers the old contiguous 1–80 list.

```js
function gaps(M){
 const R=(M+1)>>2,K=R-2-Math.floor(Math.sqrt(2*R-1)),G=new Set();
 for(let w=2;w<K;w++)for(let h=1;h<w&&w+h<=K;h++)
  if(w*h%M===0)G.add(w*h/M);
 return [...G].sort((a,b)=>a-b);
}
const J=gaps(1919);
if(J.join()!==[...Array.from({length:18},(_,i)=>i+1),20,21,22,24].join())throw Error(J);
if(gaps(5789).join()!==Array.from({length:80},(_,i)=>i+1).join())throw Error("sevenfold");
```
