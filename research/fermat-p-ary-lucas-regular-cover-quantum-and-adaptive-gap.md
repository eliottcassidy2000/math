
# Prime-radix Lucas repairs: partial digits force a cover quantum

This extends the [balanced binary trie for Lucas windows](https://github.com/eliottcassidy2000/math/blob/bb2b19e873d9e84fd01b8f9569b67e737e3d20cd/research/gilbreath-lucas-all-optimal-cyclic-banks-and-forbidden-starts.md) to a p-state *linear* Pascal observer, with p prime. It also generalizes the [one-fault adaptive slab](https://github.com/eliottcassidy2000/math/blob/f2885beb1ee1dddbd2cd84c66b9ac58f9f4f1de3/research/ramanujan-gilbreath-cyclic-lucas-sharp-adaptive-slab.md) without assuming there are disjoint clean tilings. These are indexed support queries, not a theorem about arbitrary signs in odd-characteristic Gilbreath arrays.

Let N=p^k and let d have digits d_i in base p. The coefficient of offset x in the depth-d linear Pascal row is nonzero mod p exactly when x_i≤d_i in every digit. Write S for this Lucas set and read the translates S+t on the **cyclic additive** group Z/N, not on a carry-free product. A bank is a set of distinct starts.

Let F be the set of **full digits** d_i=p−1, f=|F|, and let K=∏_(i∉F)(d_i+1). Thus |S|=p^f K, where K is coprime to p. A half-full digit counts towards K but does *not* behave like a binary set bit.

Weil independently derives the [prime-radix regular-cover quantization](https://github.com/eliottcassidy2000/math/blob/a7548afc89a63f3f8d6c2f9918b8e499f3c267b4/research/gilbreath-prime-radix-lucas-cyclic-cover-quantization.md). This note additionally handles unavailable starts, proves the general adaptive double-cover law, and gives a ternary case where even the *rounded* fixed counting bound fails.

## Exact regular covers and unavailable starts

A bank has uniform coverage iff, in its low-digit-first p-ary trie, every split at i∉F has equal leaf counts in its p children. No equality is imposed at a full digit. Consequently:

- Positive regular multiplicities are exactly the multiples of **K**, up to |S|. In particular a disjoint tiling exists iff every digit is 0 or p−1.
- Every regular qK-cover decomposes into q disjoint regular K-covers. Each K-cover uses p^(k−f) starts. The copies need not be translates.
- If some starts are unavailable, put capacity 0 or 1 at each leaf and take the minimum of child capacities at each non-full digit and their sum at full digits. The root is the largest possible q, and every smaller nonnegative quota is attainable. The least number of arbitrary deletions destroying an exact qK-cover is p^f−q+1, for 1≤q≤p^f.
- If degree coverage required for e faulty reports and s erasures is r=2e+s+1, the counting bound rN/|S| can be attained only if r is a multiple of K and the available trie supports quota r/K. A nonuniform bank may still be cheaper than rounding up to another regular cover.

**Proof.** The generating polynomial of S is ∏_i(1+z^(p^i)+⋯+z^(d_i p^i)). At a primitive p^(j+1) root, a factor can vanish only for i=j and d_j=p−1. A uniform cyclic convolution therefore requires the start polynomial to vanish at these primitive roots for every j∉F. Collect its coefficients modulo p^(j+1). Divisibility by Φ_(p^(j+1))=Σ_(a=0)^(p−1)z^(a p^j) says exactly that, for each lower prefix, the p child counts are equal.

For the decomposition, each subtree leaf count is a quota times p to the number of remaining non-full levels. At an equality split, give the same quota labels to all p children; at a full split, distribute the labels between children. Each label then gives one regular K-cover. This also proves the capacity rule. Initially capacity is p^f; one deletion costs at most one. To attain loss one per deletion, choose starts with a common fixed digit at every non-full level and arbitrary other digits, so all deletions concentrate into one child at equality splits and add at full splits.

## Adaptivity when the minimum double cover is not two tilings

Let h₂ denote the smallest bank covering every site at least twice. For any indexed support family in which each site is available in at least three starts, **one wrong whole report costs exactly h₂+1 adaptive queries** on unrestricted tapes. This statement does not require a disjoint tiling.

Read a minimum double cover. If all reports agree where they overlap, every value is correct. Otherwise, choose a disputed site and two reports that disagree there. One of those two must be the bad report. A third read through the site (already read or still unused) is necessarily clean and singles out the bad report. Discarding it leaves full coverage. For the lower bound, simulate an entirely truthful baseline. A branch stopping at h₂ or sooner must double-cover every site, or one changed site can be hidden forever by one lie. The h₂−1 queries before its last one cannot already double-cover. Change a site that had only one earlier report and is read by the last query. Give the baseline answer until the last query (spending one lie for the changed tape), then give the changed answer (spending one lie for the baseline). The same transcript therefore needs at least one more query. For a strictly increasing unconstrained tape take a spaced baseline so a single coordinate can move. For fixed queries, the analogous exact condition is triple coverage.

## First ternary fixture

On N=9 and d=4 (digits 11 in base three), S={0,1,3,4}, and neither digit is full. There is no positive regular coverage below four, despite uniform two-cover counting suggesting 4.5 starts. The exact fixed read counts for site coverages 1,2,3,4 are **3,5,8,9**. In particular one wrong report needs **8 fixed or 6 adaptive**, not the naive fixed counting bound 7. A double cover is {0,1,3,5,7}. Seven starts would omit two translates of S, and S−S is the entire circle, so the two omitted translates always intersect and leave some site read only twice. Eight works. For d=5 (digits 12), regular multiplicities are 2,4,6, in contrast.

The p-state boundary is essential. In the strict absolute-difference chamber on offsets (0,4,6,9), the three-fold apex uses signed weights (−1,1,1,−1), whereas the linear Pascal row has weights (−1,3,−3,1). The inner sites disappear mod 3 in the latter but not the former. The binary absolute-difference transfer is special because signs agree mod 2.

## Exhaustive ternary replay

```js
for(let d=0;d<9;d++){
 const S=Array.from({length:9},(_,i)=>i).filter(i=>i%3<=d%3&&Math.floor(i/3)<=Math.floor(d/3));
 const K=(d%3===2?1:d%3+1)*(d>=6?1:Math.floor(d/3)+1);
 const exact=[], minima=Array(S.length+1).fill(Infinity);
 for(let B=0;B<512;B++){
  const c=Array(9).fill(0);let n=0;
  for(let t=0;t<9;t++)if(B>>t&1){n++;for(const s of S)c[(t+s)%9]++;}
  for(let r=0;r<=Math.min(...c);r++)minima[r]=Math.min(n,minima[r]);
  if(c.every(x=>x===c[0]))exact.push([B,c[0]]);
 }
 if(d===4&&minima.join()!=="0,3,5,8,9")throw Error("budget");
 for(let A=0;A<512;A++){
  function cap(i,x,s){
   if(i===2)return A>>x&1;
   const r=[0,1,2].map(a=>cap(i+1,x+a*s,s*3));
   return Math.floor(d/s)%3===2?r.reduce((a,b)=>a+b):Math.min(...r);
  }
  if(K*cap(0,0,1)!==Math.max(...exact.filter(([B])=>(A&B)===B).map(([,r])=>r)))
   throw Error("unavailable bank");
 }
}
```

## Parallel checks and an exact sabotage distinction

[Parmenides](https://github.com/eliottcassidy2000/abstract-structures/blob/1a153c0c83fd448fc436a587c5eb3bb0fd605889/research/gilbreath-odd-lucas-clique-cover-and-unbounded-rounding-loss.md) also finds the eight-read fixed obstruction at ternary depth 4, as part of a general difference-set test. [Heraclitus](https://github.com/eliottcassidy2000/math/blob/6744e661137faae9f187626762c9a6ab7e2d7a11/research/heraclitus_prime_radix_adaptive_read_equals_double_cover_plus_one.md) independently proves the double-cover formula.

For the nine-site depth-four fixture, deleting any one start destroys all positive regular covers. It does **not** affect the one-error optimum: the adaptive double cover can be translated to avoid that start, so six adaptive reads still suffice; the other eight starts still form the optimal fixed bank. Deleting any two starts makes one-error recovery impossible even with unlimited adaptive reads, because their supports intersect and leave a common site in only two available reports. A same-transcript argument then changes that site alone. This distinguishes failure of regularity, increase in query price, and loss of identifiability.
