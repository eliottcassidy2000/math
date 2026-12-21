# Exact multivertex tensor cuts in the Gilbreath wheel language

Start from [Kaczynski's dynamic factorization](gilbreath-single-vertex-language-cut-exact-dynamic-factorization.md), which splits a layered nondeterministic language at width one. The exact criterion below also splits a genuine width-five cut in the two-anchor **P=2909** wheel model. This is the same million-half-gap fixture with indexed mod-4 endings, no height cap. The test analyzes one local window; it is not a new global cutoff or an infinite result.

## The cut register: sets of possible states for a whole word

At a layer with states Z, let P(u) be the set of states reachable with prefix word u; let Q(v) be the set from which suffix word v is accepted. Trim dead states, and omit empty supports. The compatibility tensor entry is

    M(u,v) = 1[P(u) ∩ Q(v) ≠ ∅].

Flattening this tensor is exactly a Cartesian product on the two projected languages iff the two families of nonempty supports are *cross-intersecting*. Only the inclusion-minimal supports of each family need testing. Deleting up to e arbitrary cut vertices preserves every old concatenation iff min |P(u) ∩ Q(v)| over **accepted** pairs is at least e+1; when the cut is rectangular this is the minimum over all pairs. These statements use path concatenation at the same state, not a sum of marginal counts. A disjoint pair is an exact non-factorization witness and can be returned with its two words.

Compute distinct reachable supports by reading each half from its own endpoint, reversing the graph for suffixes. For a given current support, union transitions separately for each letter, discard empty sets, and deduplicate equal supports. Keep all intermediate subsets: pruning supersets before reaching the cut is not sound since a smaller subset can die on a later letter. After checking the criterion, build the two projected graphs by treating all cut vertices as terminal for the left or initial for the right. Their concatenation through a fresh singleton represents exactly the old language. This operation does not assume that a common old state exists.

Sharp family: for m cut states choose prefix supports to be all k-subsets and suffix supports all (m−k+1)-subsets. Use individual labels for these supports with precisely their indicated incident states. All pairs join, yet for each state there is a pair whose intersection is that state alone. Thus a true rank-one Boolean flattening need not allow any old vertex to be deleted, and both structural quotient passes leave every old state different when 1<k<m. The fresh seam can compress something no deletion of old vertices can.

## Real wheel fixture

Use [the shared NFA implementation](gilbreath-two-anchor-wheel-3001-bidirectional-nfa-language.md) with [Euler's cutoff 2909](https://github.com/eliottcassidy2000/math/blob/88e8713d75e6bdc35cc52cc457f699cb9d5130c3/research/gilbreath-two-anchor-wheel-2909-narrower-windows.md). In the forced-endpoint raw rank interval [1027900,1028117], after exactly 33 absolute-difference folds with suffix/prefix/suffix structural reduction, cut after 24 output letters. The layer has 5 vertices, yet all left words reach either {0,1,2,3} or {4}, and all right words accept from {0,1,2,3,4}. Both shores have genuinely variable output letters. Thus the seam is a full rectangle with no single old state supporting every prefix. It has no tolerance for an arbitrary single cut-vertex deletion, as state 4 is indispensable in the old presentation. Replacing the seam by an independent tensor product is exact; dropping that state is not. No new input gap was read.

```js
function supports(G,k,cap=2048) {
  let curr=[1n];
  for(let i=0;i<k;i++){
    const next=new Set();
    for(let m of curr){
      const byLabel=new Map();
      for(let j=0;m;m>>=1n,j++) if(m&1n)
        for (const [v,h] of G[i][j])
          byLabel.set(v,(byLabel.get(v)||0n)|(1n<<BigInt(h)));
      for(const b of byLabel.values()){
        next.add(b); if(next.size>cap) return null;
      }
    }
    curr=[...next];
  }
  return curr;
}
// Supply the same indexed mod-4 word via halfGaps as in setup().
const z=setup(2909,halfGaps);
const l=1027900,h=1028117;
if(z.E[l]!==z.L[l] || z.E[h]!==z.L[h]) throw Error("unforced endpoint");
let G=reduce(make(z,l,h),1);
for(let i=0;i<33;i++) G=reduce(foldNFA(G,20000),1);
const k=24, p=supports(G,k), q=supports(reverse(G),G.length-1-k);
if(G[k].length!==5 || String(p?.sort())!=="15,16" || String(q)!=="31")
  throw Error("unexpected cut");
const varies=(a,b)=>G.slice(a,b).some(rows=>
  new Set(rows.flatMap(row=>row.map(e=>e[0]))).size>1);
if(!varies(0,k)||!varies(k,G.length-1)) throw Error("constant shore");
```

## Three useful imports from prior work

* [Exact marked middle-seam rank](https://github.com/eliottcassidy2000/math/blob/fdbcaef0b66278dd24692a17f4896f4501719c52/research/fermat_gilbreath_middle_seam_rank_and_fair_path_swaps_20261213.md): use an actual left/right flattening rather than marginal counts. That rank is over a field for a marked coefficient matrix; this one is a Boolean language condition and cannot be replaced by the rank of a Rule 90 or Pascal shadow.
* [Minimum invisible diagonal trades](gauss-gilbreath-face-tensor-minimum-diagonal-trades.md): face marginals can stay fixed while a joint outcome changes. Here the cut is safe only after ruling out all disjoint supports.
* [Physical erasure budgets](gauss-gilbreath-shared-driver-windows-adaptive-erasure-transition.md): a fair next comparison is to count *paths through named seam alternatives* under deletion, not erase an averaged rank. The cut resilience formula here tests deletion of NFA states, not physical prime probes, and their costs should not be conflated.

A guarded implementation can test small non-singleton widths before unfolding the next interaction and fall back to the original exact NFA when support enumeration hits its guard. The local example certifies strictly more splitting than vertex counting alone; it does not yet certify a global reduction in cutoff, work, or width.

## Direct benchmark: merge the five seam states into one

Replace every edge into layer 24 by the same label into vertex 0, take the union of the old outgoing edges for vertex 0, and apply the same structural reduction again. At row 33 this reduces the entire local graph from 939 to 715 vertices, and its maximum layer width from 45 to 38. Continuing the ordinary (unsplit) folding pipeline after that one replacement, both versions reach singleton at row 56; total reduced-edge counts over rows 33–56 inclusive are 8891 and 8449. The old peak before row 33 was 210, so this is a reduction in the tail, not in the all-time local peak. The nearest variable labels on the two shores are at positions 23 and 63 (zero-based), so the stronger independent schedule can keep the two parts separate until their next interaction.

Concurrent independent inputs: [Riemann's synthetic factorization](https://github.com/eliottcassidy2000/math/blob/b807fdb07a018ac0cbc23b973c20115eee0c0723/research/riemann-gilbreath-semantic-language-splits-beyond-single-nodes.md), [Neményi's anchor-aware pruning](https://github.com/eliottcassidy2000/math/blob/e944441544de103a928aaa1a2eb7ee2f921a6684/research/nemenyi-gilbreath-anchored-antichain-language-splits.md), and [Weil's exact missing-pair counts](https://github.com/eliottcassidy2000/math/blob/e3942848b789a48a441ff4966f7efb7ca8d214f2/research/weil-gilbreath-multi-vertex-wheel-language-split-count.md). The contribution here is the real wheel fixture, the measured effect of the replacement, and the separation of exact factorization from old-state deletion tolerance.
