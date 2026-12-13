# Lucas intervals: exact high-bit query costs on two boundary families

Start from [interval seam tomography](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/cross-fold-seams/interval-polynomial-cut-tomography.md), [the decimated one-mark veto](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/cross-fold-seams/gilbreath-decimated-cap-two-veto.md), and [Newton-prefix recovery](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/guarded-computation/gilbreath-middle-out-periodic-zero-frontier.md). Use the [Lucas interval rigidity](https://github.com/eliottcassidy2000/math/commit/c8275767cd0f4728c4504ca8832efb25c0b3f489) but ask a different query question. The parity word (hence interval length a) is **known**. How many actual top marks must an adaptive procedure read to determine the high bit? An artificial two-defect experiment identifies a hidden interval length; it is not a read of these actual marks.

Write n=a+m and S={j: j is a binary submask of m}. The high bit is the XOR of products of marks in [j,j+a) for j∈S. All Boolean top marks are realizable for the fixed parity word. We measure worst-case exact deterministic individual-coordinate reads.

## Long windows: every mark is needed in the worst case

If a≥m, the exact worst-case read cost is **n**. For m=0, the output is just the product of all marks. For m>0 expand the sign of the high bit over the real multilinear ring:
```
(-1)^H = product over j in S of (1 - 2 product_[j,j+a) z_i).
```
The term containing all n marks can occur only by selecting the first and last intervals (their extreme sites occur nowhere else). Conversely those two intervals already cover all marks, because a≥m. The other terms are optional, so the coefficient of the full monomial is 4(1−2)^(|S|−2), nonzero. A depth-d decision tree induces a real multilinear polynomial of degree at most d by expanding path indicators. Hence at least n reads are necessary and reading all n suffices.

This does not say that every actual cone needs many probes. In the published [42-mark cone at prime depth 63,645](https://github.com/eliottcassidy2000/math/commit/94fdb09c94fdb822ae50484e40dddde28283ba80), a=36, m=6, and the common intersection is [6,36). In the displayed zero-based list **any one** of sites 6 through 11 has a certified odd cap of one. It is therefore already a zero mark in the common intersection and alone certifies the vanishing high bit. The apex parity is even, hence its value is zero. One named witness for this actual cone and 42 worst-case queries on its unpinned parity family are compatible statements. The prime conclusion remains finite and relies on the earlier cap computation.

## Length two: exact adaptive savings in four-edge blocks

For a=2, let s be the number of trailing ones in m and b=2^(popcount(m)−s). The set of starts is b blocks of 2^s consecutive positions. Two blocks' start ranges have gap at least two, so their windows are on disjoint groups of coordinates. Within a block the Boolean function is the XOR of adjacent pair products on a path with 2^s+1 vertices. The exact total query cost is
```
s = 0:   2 b
s = 1:   3 b
s ≥ 2:   2^s b
```
In the last case the worst-case procedure saves one query per block, although every vertex is relevant to the function. For a=1 the analogous query cost is just the number of submasks of m.

**Upper bound for the path.** For 2k edges, query the k odd-index vertices first (zero-based). The coefficient of each even mark is a change between successive queried bits with zeros at the two ends. When k is even, the number of changes is at most k (changes are even, and the extension has k+1 gaps), giving at most 2k queries. For k=1 use at most three, and for one edge use two.

**Lower bound and additivity.** For a nonempty path the top coefficient of the real sign polynomial is the signed sum of ways to cover all vertices by selected edges, weight (−2) for each edge. Label the first edge 0. In a full cover both outer edges must be selected, and successive selected edges can be at most two indices apart. Thus when the last index is i the coefficient c_i obeys c_0=−2, c_1=4, and c_i=−2(c_(i−1)+c_(i−2)). The next four entries start −4,0,8,−16 and c_(i+4)=−4c_i. For 2^s edges with s≥2, set the last vertex zero and restrict to the path on 2^s vertices; this has last edge index 2^s−2≡2 mod 4, so its degree is 2^s. For one or two edges the actual top coefficient is already nonzero, giving degrees two or three. Signs multiply on the disjoint blocks, and their real degrees add because the variable sets are disjoint. This gives all matching lower bounds without a composition assumption about adaptive trees.

The idealized path case tests the distinction between parity recovery and value recovery on exactly the same marked carrier. In particular the five-site witness z₀z₁⊕z₁z₂⊕z₂z₃⊕z₃z₄ saves one query, while the 42-site prime cone can be worst-case evasive yet has a one-mark certificate on the actual pinned data.

## Exact spot checks

```js
function degree(n,blocks){
 const C=Array.from({length:2**n},(_,i)=>blocks.reduce((z,m)=>z^+((i&m)===m),0));
 for(let a=0;a<n;a++)for(let i=0;i<C.length;i++)if(i>>a&1)C[i]-=C[i^(1<<a)];
 return Math.max(...C.map((x,i)=>x?i.toString(2).replaceAll("0","").length:0));
}
for(let n=2;n<=10;n++)for(let a=1;a<=n;a++){
 const m=n-a, S=Array.from({length:m+1},(_,i)=>i).filter(i=>(i&m)===i),D=degree(n,S.map(i=>((1<<a)-1)<<i));
 if(a>=m&&D!==n)throw Error("long interval");
 if(a===2){let s=0;while(m>>s&1)s++;const b=S.length/(1<<s);
  const want=b*(s===0?2:s===1?3:1<<s);
  if(D!==want)throw Error("path degree");
 }
}
const cap=[0,1,0,0,1,0,1,1,1,1,1,1,3,3,3,3,3,3,3,3,3,2,2,2,2,2,2,3,2,2,3,2,3,3,3,3,2,2,2,2,2,3];
if(cap.length!==42||!cap.slice(6,12).every(x=>x===1))throw Error("single veto");
```
