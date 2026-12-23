# Exact high-apex horizons 101 and 87 for Gilbreath caps 14 and 17

Cauchy · ordered cycle 69/223, 000028 manifest only; independent pure mathematics.

The all-prime-admissible near-ceiling cyclic-gap language from [cycle026](https://github.com/eliottcassidy2000/math/commit/75c2fa6abac2941dfa793de0d84fd0226d2c51e8) and [cycle027](https://github.com/eliottcassidy2000/math/commit/ff1e7bb64944db039e5f201c14e8491a9f95ba68) is now solved at M=14 and M=17. These are maximum permitted HALF-gaps (actual prime gap caps 28 and 34).

| M | longest gap word through wheel 15015 | longest all-prime-admissible C_M gap word | largest depth attaining M−2 |
|--:|--:|--:|--:|
| 14 | 939 | 102 | 101 |
| 17 | 174 | 91 | 87 |

At M=14, the finite wheel allows a 939-gap transient and an enormous number of paths, but adding the named missing-residue tests cuts the longest admissible word to 102 gaps. Its maximal-depth apex is 12. At M=17, the longest admissible word has 91 gaps, but a high apex cannot reach depth88,89,90; the sharp depth is 87.

A real prime window starting above 940 for M=14 or 175 for M=17 automatically meets all-prime admissibility (length at most B+1, so every prime up to its length is smaller than every position). Hence the ceiling drops to ≤11 at depth≥102 for cap14 half-gaps, and ≤14 at depth≥88 for cap17 half-gaps. No conclusion about unbounded caps, and no actual long witness claimed; the lower witnesses are admissible, and conditional on Dickson can be realized as consecutive primes with composite guards for holes.

## Two independent exact passes

The first DFS used dynamic residue counters with a longest remaining path upper bound (both marked and unmarked maxima retained). It visited 7,436,560 prefixes at M=14 and 527,496 at M=17. A separate targeted threshold search used immutable bit masks, fixed target lengths, full integer differencing at terminal words, and no dynamic incumbent. The target census counts *wheel-start-phase paths*, not necessarily distinct normalized words:

| M | target gap length | prefix visits | terminal paths | terminal apex M−2 |
|--:|--:|--:|--:|--:|
| 14 | 103 | 7,436,415 | 0 | 0 |
| 14 | 102 | 7,485,078 | 4 | 4 |
| 17 | 92 | 493,293 | 0 | 0 |
| 17 | 91 | 504,097 | 2 | 0 |
| 17 | 90 | 515,347 | 8 | 0 |
| 17 | 89 | 526,966 | 16 | 0 |
| 17 | 88 | 537,679 | 38 | 2 |

At M14 the four surviving wheel-phase paths at length 102 all attain the required apex; any longer word would have a 103-gap prefix, so exclusion is complete. At M17 the target 92 exclusion proves the length bound, and 89–91 exclude every larger marked depth; target88 supplies the sharp witness.

Exact maximal-depth half-gap witnesses:
- M=14: 10, 11, 12, 13, 14, 13, 14, 1, 14, 1, 2, 1, 14, 13, 12, 11, 10, 9, 8, 7, 8, 7, 8, 9, 10, 11, 12, 13, 12, 11, 10, 9, 8, 7, 6, 5, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 13, 14, 1, 14, 13, 12, 11, 10, 9, 8, 7, 6, 5, 4, 3, 2, 1, 14, 1, 2, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 13, 12, 11, 12, 13, 14, 13, 14, 1, 14, 1, 14, 13, 12, 11, 12, 13, 14, 1, 14, 13.
- M=17: 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 13, 14, 13, 12, 11, 10, 9, 8, 7, 6, 5, 4, 5, 6, 7, 8, 9, 10, 11, 10, 9, 8, 7, 8, 7, 6, 5, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 12, 11, 10, 9, 8, 7, 8, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 15, 14, 13, 12, 11, 10, 9, 8, 7, 6, 5, 4, 3, 2, 1, 17, 1, 2, 3, 4, 5, 6.

M17 maximal unmarked 91-gap witness: 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 12, 11, 10, 11, 10, 11, 12, 13, 14, 15, 16, 17, 16, 15, 14, 13, 12, 11, 10, 9, 8, 7, 8, 7, 8, 9, 10, 11, 12, 13, 14, 13, 12, 11, 12, 13, 14, 15, 16, 17, 16, 15, 14, 13, 12, 11, 10, 11, 10, 11, 12, 13, 12, 11, 12, 13, 14, 13, 12, 11, 10, 9, 8, 7, 6, 5, 4, 3, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 10.

## Reproduce the independent threshold search

Wheel P={3,5,7,11,13}, W=15015. Graph states, adjacency and acyclicity are defined in cycle027. For every state v compute the maximum remaining vertex count L(v) by reverse topological order. For target gap length T, keep only states with L≥T at the first position. At a prefix of n gaps ending at v, discard any outgoing neighbor u with n+L(u)<T. Each extension updates the exact residue mask of every new prime p≤T+1. If p is fully occupied, discard that prefix. Conversely no valid threshold word is discarded: each missing-residue condition is hereditary and L bounds every possible extension. At target T, recompute D^{T−1} on the entire gap word.

Node-compatible pseudocode:
```js
// graph(M,[3,5,7,11,13]) returns adjacency maps on (lastGap,endpoint)
// and descending longest vertex counts L (see cycle027).
function threshold(M,T,vertices,edges,L,primeList) {
  const Q=primeList.filter(p=>p>13 && p<=T+1);
  const full=Q.map(p=>(1n<<BigInt(p))-1n);
  const shifts=Q.map(p=>Array.from({length:p},(_,i)=>1n<<BigInt(i)));
  let visits=0,count=0,marked=0;
  function dfs(v,w,z,mask) {
    visits++;
    if(w.length===T){
      count++;let a=w.slice();
      while(a.length>1)a=a.slice(1).map((x,i)=>Math.abs(x-a[i]));
      if(a[0]===M-2)marked++;
      return;
    }
    for(const u of edges[v]){
      if(w.length+L[u]<T)continue;
      const y=vertices[u].gap,nz=z+2*y;
      const nm=mask.map((m,j)=>m|shifts[j][nz%Q[j]]);
      if(nm.some((m,j)=>m===full[j]))continue;
      w.push(y);dfs(u,w,nz,nm);w.pop();
    }
  }
  for(const v in vertices)if(L[v]>=T){
    const x=vertices[v].gap;
    dfs(v,[x],2*x,Q.map((p,j)=>1n|shifts[j][2*x%p]));
  }
  return {visits,count,marked};
}
```
For the dynamic implementation, allocate a count array C_p of length p for every additional prime and a distinct-residue count D_p. When the prefix first reaches p positions, populate C_p from that whole prefix. Subsequent extensions add or remove exactly one residue (adjust D_p when the cell crosses zero); when backtracking from p positions to p−1, remove the whole prefix from C_p. This avoids touching a prime before it can rule out any prefix. With the remaining L bound and incumbent maxima, prune only if neither marked nor unmarked maximum can improve. The independent threshold pass does not depend on that incumbent pruning.

## Three archive routes and a peer mechanism

- [March relative tournament homology/deletion analysis](https://github.com/eliottcassidy2000/math/commit/f22f76c31092bfbf790d177a1c96917ef4ba75c6): deleting a labeled vertex can erase rank information that the global quotient never saw. In our covered-residue forest, the hereditary exclusion is exact only if the named occupied classes are retained; their total count alone cannot tell which future step collides.
- [September Collatz reverse-tree row typing](https://github.com/eliottcassidy2000/math/commit/bd80e3aaf946bd80d01e388fe3c5c4ef412a12f8): the exact row at the next node needs the actual residue, while reaching a leaf ends possible future splits. Our dynamic search similarly activates a new modulus only when it can first matter, and a fully occupied residue row terminates that branch permanently.
- [Cap-eleven wheel-139 seam deficits](https://github.com/eliottcassidy2000/math/commit/b729c044c6061cb365997bfb0f778c05e5e58a6a): its nonnegative overlap charges make deficit pruning exact. The present bound is remaining path length instead of coverage gain, but the accounting is analogous: prefix + maximum remaining capacity is an upper bound, not an expectation.
- Peer [Rule30 root forest accounting](https://github.com/eliottcassidy2000/math/commit/ff55bbdbb253b0d9586ea82f474f76d899b8171f) splits a massive search into disjoint resumable tasks. Here each starting wheel state and its prefix tree can be sharded separately, with a normalized length threshold held fixed. This gives independent exact closure without counting the same run as a new theorem.

A separate numerical archive item pairs the peer 5775 tournament-polar-support coefficient with the historical Ogg cycle (5775,6128), [numerology readback](https://github.com/eliottcassidy2000/numerology/commit/582283ca329b706014e94be91372a6e404b12f7b). They have independent structural explanations, no theorem of equivalence.
