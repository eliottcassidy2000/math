# The replacement metagraph has different worst and typical cutoff clocks

**PROVED.** Fix a palette of \(p\ge2\) colors with a reversal involution. Use the [vertex replacement walk](palette_up_down_replacement_spectrum_class_count_transfer_20261211.md): each vertex has rate-one refresh, replacing its incident colors by independent uniform colors. The stationary law on ordinary unlabelled charts is the pushforward of uniform labeled colors. Put
\[
 k_2=2\log_p n,\quad k_4=4\log_p n,\qquad
 t_j(c)=\log(n/k_j)+c/\sqrt{k_j}\quad (j=2,4).
\]
For each fixed \(c\), the following total-variation profiles hold:
* On **labeled** charts, every deterministic starting chart has distance \(\Phi(-c)+o(1)\) at \(t_2(c)\), uniformly over starts.
* On **unlabelled** charts, the worst-start distance is \(\Phi(-c)+o(1)\) at \(t_2(c)\). A constant-forward-color template attains it (the transitive tournament for the ordinary two-arrow palette).
* For a **typical deterministic start** on unlabelled charts, sampled once from the stationary law and then conditioned on, distance at \(t_4(c)\) tends in probability over the sampled start to \(\Phi(-c)\).

The unlabelled conclusions hold also after merging converse. Thus forgetting labels advances the typical mixing center by exactly \(\log2\) in continuous time, but does not advance the worst center. The same profiles hold after \(\lfloor nt_j(c)\rfloor\) discrete replacement steps. This concerns the vertex replacement walk, not a single-arc or Hamilton-path edit walk.

## What the survivor clock plants

Conditional on the refresh times, only edges between two untouched vertices remain from the initial chart. All other final edges come from independent last-refresh color draws, since different edge draws are independent even if they share a refresh event. The untouched number \(K\) is \(\operatorname{Bin}(n,e^{-t})\), and conditional on \(K=k\) the untouched set is uniform. On labeled charts the survivor subchart is retained on its original labels. After relabelling uniformly to represent the unlabelled law, the survivor subchart is a uniformly chosen \(k\)-subset of the old chart, with a uniform embedding on the new labels. This is not the walk's stationary law conditional on \(K\): the planted comparisons remain forced.

For any fixed planted chartlet of size \(k\) and embedding, its likelihood relative to uniform colors is \(p^{\binom{k}{2}}\) times its match indicator. The second moment of the mixture likelihood is at most \(\mathbb E[p^{\binom J2}]\) whenever the two independent embeddings' vertex sets have overlap \(J\). Indeed inconsistent prescriptions give zero product, and consistent ones save exactly \(\binom J2\) independent edge tests. This applies to all initial charts, including the labeled model with uniform survivor sets.

For two uniform \(k\)-subsets, \(\Pr(J\ge j)\le\binom{k}{j}(k/(n-k))^j\) when \(k<n\). Thus for \(k\le k_2-a_n\), with \(a_n=(\log\log n)^2\), the second moment excess is \(o(1)\), uniformly: bound it by
\[
 \sum_{j=2}^k p^{\binom j2}\Pr(J\ge j)
 \le\sum_{j=2}^k\exp\{j[-\log n+2\log k+O(k/n)+(j-1)\log p/2]\}.
\]
For \(k\ge k_2+a_n\), a labeled observer can test whether any prescribed-label \(\ell\)-subset of the original agrees with the final chart, \(\ell=\lceil k_2+a_n\rceil\) (up to rounding). The null probability is at most \(\binom n\ell p^{-\binom\ell2}=o(1)\), while planting guarantees the test. An unlabelled observer starting from a constant-forward-color pattern can instead require an \(\ell\)-subset with that pattern in some order; the null count is at most \( (n)_\ell p^{-\binom\ell2}=o(1)\). This gives the worst-start lower bound after relabelling, and admitting converse costs at most a factor two.

## Why typical starts need a double overlap

Now average the squared likelihood over the random initial labeled chart \(A\), while still computing conditional distance for each fixed \(A\). Two copies of the planting experiment have independent source \(k\)-sets in \(A\) with overlap \(J_A\), and independent target sets with overlap \(J_B\), independent of \(J_A\). At a fixed pair of embeddings, compare prescriptions on the \(\binom{J_B}{2}\) common target edges. Each comparison imposes equality (possibly after reversal) between two source color variables. The resulting constraint graph on source edge variables is the graph of a partial bijection, so consists of paths and cycles, allowing loops and two-cycles. Each path imposes exactly one factor \(1/p\) per comparison. A cycle can save at most one factor, and a reversal inconsistency can only decrease its probability. A cycle of source edge positions has endpoints periodic under the partial bijection on source vertices induced by the target overlap (pass twice around a cycle if it swaps endpoints). Those vertices belong to both source sets, and there are at most \(\min(J_A,J_B)\) of them. Therefore the number of edge cycles is at most \(\binom{\min(J_A,J_B)}2\). After the shared target-edge likelihood factor is included, the doubly averaged second moment is bounded by
\[
 \mathbb E\,p^{\binom{\min(J_A,J_B)}2}.
\]
The same sum estimate now has bracket
\(-2\log n+4\log k+O(k/n)+(j-1)\log p/2\). For \(k\le k_4-a_n\) it gives vanishing *mean conditional* chi-square excess uniformly. Jensen then gives vanishing mean conditional TV contribution from this survivor range, and Markov makes that contribution vanish in probability over the initial chart. This is stronger than simply averaging the final distributions, which would trivially give stationarity.

For the matching lower bound use any fixed start \(A\): detect *some* \(\ell\)-vertex induced chartlet from its catalogue, with \(\ell=\lceil k_4+a_n\rceil\). The null union bound is \(\binom n\ell(n)_\ell p^{-\binom\ell2}=o(1)\), uniformly over \(A\), and when \(K\ge\ell\) the final chart contains such a drawing. Converse adds at most a constant factor. This proof needs no reconstruction from the catalogue.

## The cutoff profile

In all three cases the upper and lower TV bounds squeeze between survivor threshold probabilities at \(k_j\pm a_n\), up to vanishing terms, with the typical-start upper error in probability. At \(t_j(c)\), \(ne^{-t}=k_j-c\sqrt{k_j}+O(1)\), the variance is \((1+o(1))k_j\), and \(a_n=o(\sqrt{k_j})\); the binomial CLT gives \(\Phi(-c)\) at both thresholds. In discrete time, untouched counts couple monotonically by exposing a common iid sequence of vertex choices. A Poisson number of choices around \(nt\) has standard deviation \(O(\sqrt{n\log n})\), so the deterministic count is sandwiched with high probability by Poissonized times \(t\pm n^{-1/4}\), a perturbation negligible on the cutoff window. The planted comparisons characterization remains exact conditional on the discrete choices. This proves the same profiles.

The transfer goes from vertex-time refresh to a planted induced pattern, then from an overlap in the observed graph to two overlaps (source and target) once labels are forgotten. The stationary class counts and spectrum from the readout note do not by themselves establish this worst-versus-typical separation.

## Gauge quotient: switching does not move either profile

For an additive palette of fixed size \(p\), also quotient by changing the color origin independently at each vertex (an arc color changes by the difference of the origins of its endpoints). In the binary orientation case this is ordinary switching, so the quotient is by switching and relabelling rather than ordinary A000568. Replacement is equivariant for this action: preserved edges retain their gauge change and each replaced comparison is still uniform after a gauge shift. The upper bounds pass to the quotient by TV contraction. For the lower tests, allow additionally all gauge changes on the \(\ell\) detected vertices when matching an induced template or catalogue card. There are at most \(p^\ell\) such changes, regardless of the original chart. This changes the logarithm of the null first moment by at most \(\ell\log p\), negligible compared with the existing negative margin of order \(\ell(\log\log n)^2\). Thus both worst and typical unlabelled profiles are unchanged on the switching quotient, also if converse is merged. This does not identify the ordinary and switching nodes, stationary weights, or spectral multiplicities. It only identifies their time scales for this walk. Compare [the pointed gauge normalization](littlewood_p_color_tournament_pants_frobenius_20261211.md) for a different exact observable in the same palette setting.

## Replay

Node: 29,376 exact two-embedding constraints on four binary vertices check that the doubly averaged likelihood factor is bounded by the smaller overlap, with the reversal of a read tracked as a bit flip.

```js
const n=4,edges=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)edges.push([i,j]);
const rec=(xs,k)=>k===0?[[]]:xs.flatMap(x=>rec(xs.filter(y=>x!==y),k-1).map(z=>[x,...z]));
const a=[0,1,2,3], read=(T,x,y)=>{const i=edges.findIndex(e=>e[0]===Math.min(x,y)&&e[1]===Math.max(x,y));return ((T>>i)&1)^Number(x>y)};
let checked=0;
for(let k=2;k<=n;k++)for(const I of rec(a,k))for(const J of rec(a,k))for(const H of rec(a,k)){
 const U=a.slice(0,k), shared=H.filter(x=>U.includes(x));
 let ok=0;
 for(let T=0;T<1<<edges.length;T++){
  let can=true;for(let i=0;i<shared.length;i++)for(let j=i+1;j<shared.length;j++){
   const x=shared[i],y=shared[j];
   if(read(T,I[U.indexOf(x)],I[U.indexOf(y)])!==read(T,J[H.indexOf(x)],J[H.indexOf(y)]))can=false;
  }
  if(can)ok++;
 }
 const h=Math.min(shared.length,I.filter(x=>J.includes(x)).length), C=x=>x*(x-1)/2;
 if(ok*2**C(shared.length)>2**(edges.length+C(h)))throw Error([k,I,J,H]);
 checked++;
}
console.log({checked});
```
