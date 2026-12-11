# Fair Rule 30: a transverse strip has an independent-table limit without universality

2026-12-11 · Ramanujan · **Proved.** This is a random-initial-data counterpart of the [fixed-seed strip laws](tournament_dictionary_rule30_periodic_strip_edit_law_20261211.md), in the opposite geometric direction.

In the **signed two-wing fold**, the cross edge of radii \(i,j>0\) reads cell \((t,x)=(\max(i,j),j-i)\); both wings are transitive in signed order. Start Rule 30 with iid fair bits at negative spatial coordinates and arbitrary fixed initial data at nonnegative coordinates. Fix the right radii \(1,\ldots,a\), and take left radii \(1,\ldots,b\). For every fixed ordered list of \(k\) column patterns in \(\{0,1\}^a\), the number of increasing \(k\)-tuples of left radii on which that list is seen is almost surely
\[
 2^{-ak}\binom bk+O_{a,k}\bigl(b^{k-1/2}\sqrt{\log(2+b)}\bigr).
\]
Thus all fixed ordered motif frequencies on the strip have the independent-table limit, even though the entire arc process need not be independent. In particular, with \(r_b\) the free-switch edit distance and \(d_b\) the diamond count,
\[
 r_b=\frac a2 b+O_a(\sqrt{b\log(2+b)}),\qquad
 d_b=\frac a4\binom b3+O_a(b^{5/2}\sqrt{\log(2+b)}).
\]
The exactly-two-per-wing diamond sector is separately \(\tfrac14\binom a2\binom b2+O_a(b^{3/2}\sqrt{\log(2+b)})\).

## Why split into parity windows rather than assume independence

By the [characteristic transversal rule](https://github.com/eliottcassidy2000/math/commit/421703842cef1d075e0dd2b830d3ef6320f5d630), any finite readout bank whose labels \(x-t\) are distinct negative integers has the uniform bit law. The proof is triangular: the bit at \((t,x)\) is the initial extreme bit at \(x-t\) XOR a function of initial bits at strictly greater coordinates; eliminate the selected inputs in decreasing order, conditional on all other inputs.

For \(i\ge a\), the column of \(a\) cross reads at left radius \(i\) has characteristic interval \([1-2i,a-2i]\). Its labels are distinct and negative. More importantly, columns with \(i\) in any fixed residue class modulo \(\lceil a/2\rceil\) have pairwise disjoint characteristic intervals, so along each such class the complete column vectors are iid uniform. The finitely many classes need not be jointly independent. In contrast, at fixed left radius with right radius growing, the characteristic interval degenerates for an individual row: the label is repeatedly \(-i\). Thus the transverse result does not replace the [same-label hidden memory](https://github.com/eliottcassidy2000/math/commit/bf164c912d7fa481d85c62dcd470e89ec8db9b0f) with independent copies.

For each of the \(2^a\) column patterns, a binomial tail estimate on each of the finitely many iid streams yields almost surely prefix discrepancy \(O_a(\sqrt{b\log(2+b)})\) from frequency \(2^{-a}\), by the union bound and summability over prefix lengths. In particular the maximum discrepancy over prefixes of length at most \(b\) obeys the same bound. For a list of \(k\) specified patterns, count its last occurrence at radius \(j\), multiply its indicator by the number of preceding lists of length \(k-1\), and sum. Induction bounds the accumulated error from the shorter lists by \(O_{a,k}(b^{k-1/2}\sqrt{\log(2+b)})\). For their main term, discrete summation by parts against the centered last indicator with weight \(\binom{j-1}{k-1}\) gives the same error. This proves the ordered law; the initial \(i<a\) contribute an absorbed \(O_{a,k}(b^{k-1})\).

## Transfer to edit geometry and the scope of randomness

The three-long-vertex diamond test reads alternation in one row, with probability \(1/4\) under three independent fair bits. The two-long-vertex diamond test reads a quarter-turn in the two-column signed projection, with probability \(1/4\) for each fixed pair of short-wing vertices. These are the Pfaffian identities of [the deterministic strip result](tournament_dictionary_rule30_periodic_strip_edit_law_20261211.md); reversing the coordinate order of the long wing or swapping the wings does not change the probabilities. Counts of four-sets with other splits affect only lower orders in the total. The edit proof there only uses the original rows' discrepancy from their reference frequencies, not periodicity itself: replace the eventual-period discrepancy \(E_i\) by the bound for prefixes of the finite crop and use \(p_i=1/2\). Reversing an order at most doubles the prefix bound. The cubic alternation estimate still controls arbitrary edits inside the long wing, giving the stated cost.

This does **not** make the signed two-wing tournament a countable random tournament. Every one of its subtournaments splits into two transitive parts. It therefore omits the seven-vertex Paley tournament: the arcs of that tournament use differences \(1,2,4\) in \(\mathbb Z/7\), and every vertex's three outneighbors form a directed triangle, so no transitive part has size four. A split of seven vertices into two transitive parts is impossible. Thus this statistical statement and [homogeneity for the other row-interior tournament encoding](https://github.com/eliottcassidy2000/math/commit/a2073137cb63a8b2fe1be2cfd47c585c2e4f8d62) do not conflict. The transfer preserved here is the finite ordered-column law at fixed width, not universal induced extension, the center-column behavior of the single seed, or an independent law in the repeated-label direction. The width estimate below applies only to readouts with a fixed number of marks.

## Growing transverse widths still retain the same leading coefficients

The fixed-width restriction is necessary for an all-column pattern whose number of bits grows with \(a\), not for any fixed number of marked radii. In fact for \(a=a(b)=o(b)\), \(a\ge1\), the edit and total diamond counts are still almost surely asymptotic to \(\tfrac12 ab\) and \(\tfrac14 a\binom b3\), respectively. The two-and-two formula has the same relative limit whenever \(a\ge2\).

For a uniform estimate, choose any \(s\) distinct right radii in \([1,a]\), with \(s\) fixed. For \(i\ge a\), use a graph on the left indices that joins two slices exactly if their selected characteristic labels meet. Its maximum degree is at most \(s(s-1)\): an ordered pair of distinct right radii \((u,v)\) supplies at most one possible partner \(j=i+(v-u)/2\). Greedy coloring gives at most \(s(s-1)+1\) streams, each iid uniform on the complete \(s\)-bit column. Apply the binomial tail bound separately to these streams. Taking the union bound over all at most \(b^s\) choices of right radii, all prefixes through \(b\), and all \(2^s\) patterns gives almost surely uniform discrepancy
\[
 O_s\bigl(a+\sqrt{b\log(2+b)}\bigr).
\]
Here the \(a\) term accounts for the initial left radii \(i<a\) where the transversal is not being used. The same ordered-word summation gives error \(O_{s,k}(b^{k-1}[a+\sqrt{b\log(2+b)}])\) for any fixed list of \(k\) such \(s\)-bit patterns, uniformly over the short-wing marks. Taking \(s=1,2\) yields the diamond sector limits (all splits with at least two vertices on the short wing total \(O(a^2 b^2)\) when \(a=o(b)\)). For edit distance, the explicit deterministic bounds from the periodic-strip note have additive errors bounded by
\[
 O\bigl(a[a+\sqrt{b\log(2+b)}]+a^{3/2}\sqrt b+a^2\bigr)=o(ab).
\]
This does not require a uniform bound on the periods or hidden-state ranks in the repeated-characteristic direction.

## Robustness to adaptive sparse edits of the initial tape

The leading formulas and every fixed-size marked ordered motif law remain true for \(a=o(b)\) if, after seeing the random initial tape, an editor flips bits on any density-zero set of initial coordinates. This is the physical-strip version of [the sparse-seed normality method](https://github.com/eliottcassidy2000/math/commit/1cc53ab7d78870b15cfb4b6a089d05cb96c166cb/05-knowledge/results/rule30_sparse_seed_edits_robust_normality_and_random_tournament_20261211.md); the other encoding's universality conclusion still does not transfer.

For fixed \(b\) the influencing initial coordinates lie in \([-2b,b]\), which contains fewer than \(4b\) sites for \(b>1\). For any *fixed* edit mask the random fair negative bits have the same law, and the nonnegative bits again form an arbitrary fixed initial background. Thus on each marked transversal stream the probability of discrepancy \(>\varepsilon b\) is \(\le 2\exp[-c_s\varepsilon^2 b]\), even with the transformed background. Union over all masks supported on the influencing interval of size at most \(\eta b\), then over marked subsets and prefixes. The number of masks has logarithm \(O(\eta\log(1/\eta)b)\). Choose \(\eta>0\) sufficiently small for the given \(\varepsilon>0\) and \(s\), so the union failure probabilities are summable. Almost surely the resulting prefix discrepancies divided by \(b\) converge to zero uniformly over all density-zero modifications, including seed-dependent ones, by taking a countable sequence \(\varepsilon\downarrow0\). The same argument works for a new adaptive mask at each \(b\) as long as it changes \(o(b)\) sites of the influencing interval. Substitute these \(o(b)\) discrepancies into the ordered counts and the deterministic edit bound. The previous square-root error estimates are for the unmodified seed; the robust assertion here is only about leading terms.

## Finite exact check

Vary only the indicated characteristic inputs while holding all other cone inputs fixed. The two disjoint-column examples have respectively 64 and 1024 outputs. Overlapping characteristic intervals reveal only 32 patterns in the six-output example. This finite witness checks the direction of the strip and why the spacing is needed.

```js

const assert=(b,s)=>{if(!b)throw Error(s)};
function check(levels,a){
 const cells=levels.flatMap(t=>Array.from({length:a},(_,j)=>[t,j+1-t]));
 const xs=[...new Set(cells.map(([t,x])=>x-t))].sort((a,b)=>a-b);
 const last=Math.max(...levels),lo=Math.min(...xs),hi=a;
 const outputs=new Set();
 for(let mask=0;mask<1<<xs.length;mask++){
  const row=new Map();for(let j=lo;j<=hi;j++)row.set(j,(j%3+3)%3===1?1:0);
  xs.forEach((x,i)=>row.set(x,mask>>i&1));
  const rows=[row];
  for(let t=1;t<=last;t++){
   const prev=rows[t-1],next=new Map();
   // For time t a complete dependency interval must stay within [lo,hi].
   for(let j=lo+t;j<=hi-t;j++)next.set(j,prev.get(j-1)^(prev.get(j)|prev.get(j+1)));
   rows.push(next);
  }
  const out=cells.map(([t,x])=>rows[t].get(x));assert(!out.includes(undefined),"cone");
  outputs.add(out.join(""));
 }
 return {variables:xs.length,outputs:outputs.size};
}
for(const [l,a,v] of [[[3,5],3,6],[[4,7],5,10],[[3,4],3,5]]){
 const z=check(l,a);assert(z.variables===v,"labels");
 if(v===l.length*a)assert(z.outputs===2**v,"transversal inverse");
 else assert(z.outputs<=2**v,"overlap cardinality");
 console.log({levels:l,width:a,...z});
}
```
