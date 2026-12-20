# The four-unit ceiling and five-unit break for odd-prime differences

Write g_i=(p_(i+1)−p_i)/2 on consecutive odd primes, and take two successive rows of absolute differences of g. Count a run of *positive* entries divisible by a prime q≥11, using half-gaps g≤H on its input cone. The earlier [near-threshold analysis](https://github.com/eliottcassidy2000/math/blob/33affa119f00da85ce56cde35721c36bca54393a/research/littlewood-gilbreath-second-row-odd-prime-thresholds-and-sharp-caps.md) covers H through q+3.

At H=q+4 the exact **admissible-shape** length is:
- q≡2 mod 3: **2**.
- q≡1 mod 3: **5, 4, 6, 6** for q≡1,2,3,4 mod 5 respectively.

These are unconditional actual-prime upper bounds and are sharp for actual consecutive primes conditional on Dickson. At H=q+5 the q≡2 mod 3 ceiling is **4**, likewise sharp for admissible shapes. On the q≡1 mod 3 side, **no constant independent of q bounds admissible length**, and no such constant can bound actual length if Dickson holds.

## Why only the two shores matter
All positive output cells in question equal q (H−1<2q). Therefore the first-difference heights alternate r and q+r, where 0≤r≤H−q−1. When H=q+t with q>2t, a long first-difference edge connects a∈[1,t−r] to q+r+a. Each adjacent short edge can only stay within the corresponding shore [1,t] or [q+1,q+t], including at a terminal edge: shifting a long-edge endpoint by ±r stays in those intervals whenever the result remains in the allowed range. Every positive-output word has a long edge, so the two-shore enumeration below is exhaustive. On the named shores both edge predicates and the mark tests depend only on q modulo 3·5·7. A real starting prime ≤7 cannot be exceptional here: the first triple of half-gaps at each such odd start has second difference less than 11.

For t=4, or for t=5 with q≡2 mod 3, the replay proves that no ninth half-gap is possible even with just these three odd primes tested. Every winner has at most nine marked prime sites, so any prime beyond 7 is inactive. The prime 2 is inactive for full offsets, which are even. Hence the entire shapes are admissible. Passing examples at q≡1 mod 3 and q≡3 or 4 mod 5 include the six-output word (4,3,q+4,q+3,2,1,q+2,q+1). The t=5, q≡2 mod 3 winner (3,1,q+3,q+5,3,5) always gives four outputs.

```js
function ceiling(q,t) {
 const shore=Array.from({length:t},(_,i)=>i+1);
 const labels=[...shore,...shore.map(a=>q+a)],ps=[3,5,7];
 const full=ps.map(p=>(1<<p)-1);
 let best=0;
 for(let r=0;r<t;r++) for(let rail=0;rail<2;rail++) for(const a of labels)
  walk(r,a,rail,a,ps.map(p=>1|(1<<(a%p))),1);
 return best;

 function walk(rr,a,rail,sum,mask,n) {
  if(n===9)throw Error("unexpected ninth gap");
  best=Math.max(best,n-2);
  const d=rr+rail*q;
  for(const b of labels) if(Math.abs(a-b)===d){
   const h=mask.map((m,j)=>m|(1<<((sum+b)%ps[j])));
   if(h.every((m,j)=>m!==full[j]))walk(rr,b,1-rail,sum+b,h,n+1);
  }
 }
}
for(let q=105;q<210;q++) if(q%3&&q%5&&q%7){
 const e=q%3===2?2:({1:5,2:4,3:6,4:6})[q%5];
 if(ceiling(q,4)!==e)throw Error(["q+4",q]);
 if(q%3===2&&ceiling(q,5)!==4)throw Error(["q+5",q]);
}
```

## A repeatable four-gap board
Take the word (3,q+4,q+5,4) and repeat it. Its first differences alternate q+1 and 1, even across the seam. For any desired finite word length N≥3, choose q≥11 prime with q≡−8 modulo every odd prime ≤N+1; this is a reduced class, so [Dirichlet's theorem](https://dms.umontreal.ca/~koukoulo/documents/publications/pnt.pdf) permits arbitrarily large such q. For any one of those primes, a whole block advances by 0 and its mark offsets are in {0,3,−1,−4}. Modulo 3 this set uses only two classes; modulo every odd prime ≥5 it uses at most four. The higher primes cannot be covered by N+1 marks. Thus each N-gap prefix is jointly admissible, yields N−2 positive outputs, and sits under H=q+5. This construction does not maintain any fixed q while N grows.

To transfer each finite admissible pattern under Dickson, choose a distinct extra prime larger than the span for each omitted odd position, and force that position composite using CRT. Every marked form stays nonzero at these selected primes because the marked positions are distinct and all offsets differ by less than the guarding prime. Other primes retain admissibility. This is a conditional transfer for the whole bank, not an actual-prime construction.

The [finite-difference observation atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/c0b6151cc032ca8c911eb93fbc7abbc260caedbc/abstract-concepts/finite-difference-local-projection-hull.md) distinguishes retaining named sites from just counting parity. The two-shore walk keeps named positive amplitudes first, then retains the prefix mark set. Its four-gap periodic reset (sum 2(q+8)) is exactly what the mod-2 shadow would erase. This does not control zeros, higher difference rows, a Cramér-scale actual-prime gap bound, or the Gilbreath boundary at 2.
