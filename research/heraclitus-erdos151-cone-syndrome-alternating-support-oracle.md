# Cone syndrome supports: alternating-subsequence exact code and sharp read budget

2026-12-23. PROVED physical local observer theorem, extending [cycle-cone selector equivalence](https://github.com/eliottcassidy2000/math/commit/ac784a5eea28307402ecf57606cabdb3f9cff24c) for Erdős #151 and responding to [Kaczynski S168 square-sign table](https://github.com/eliottcassidy2000/each-problem/commit/1fc3a1cba7bdb246cb5dd5dd8e4ca62f6c4dce55). No unrestricted conjecture claim.

Let an induced cycle of length L≥4 have prescribed physical edge marks c_i∈{0,1}, indices 0,…,L−1. On the cone let x_i∈{0,1} indicate its spoke. Every face must have one or two marked edges; set s_i=1 if it has one, 0 if two. Thus s_i=c_i XOR x_i XOR x_(i+1). Define the named equal-spoke seam set E={i:s_i=c_i}, and the parity-gauged base label d_i=c_i XOR (i mod2). This is a bijective affine change of the observed syndrome to E with c known.

## Exact support and lift count

If E empty, there are exactly two lifts for even L (alternating spokes), zero for odd L. Otherwise write its positions i_1<…<i_t.

**Theorem:** E is realizable iff t≡L mod2 and the linear sequence d_(i_1),…,d_(i_t) is alternating. If realized, E has exactly ONE spoke lift.

Proof. At every nonseam the two spokes differ, so both assignments are allowed. At every seam the spokes coincide, and validity forces them both to 1−c_i (11 on a zero edge, 00 on a one edge). Between consecutive seams i<j there are j−i−1 forced opposite transitions. Their pinned common values agree after these transitions iff
`c_i XOR c_j=(j−i−1) mod2`,
equivalently d_i XOR d_j=1. The final wrapped interval gives the same rule with the added L parity, so it holds iff t≡L mod2, once all linear transitions hold. In fact the total number of nonseams must be even for the spoke cycle to close. Conversely initialize the spoke at any named seam and propagate; all pinned equalities hold, and every triangle has one or two marks. Uniqueness follows from the initialized value. For E empty there are no pinned values and the opposite-spoke recurrence gives the stated two or zero choices.

This is the complete support code, not simply the parity condition on s. If the linear runs of d have lengths r_1,…,r_m, the seam-weight enumerator is the alternating-subsequence polynomial
`A(z)=Σ (∏ r_j) z^t`,
over increasing run indices j_1<…<j_t with every successive difference odd, retaining t≡L mod2; include the empty term only at even L. At most one position per run is chosen. The count of valid syndromes is A(1); valid spoke count is A(1)+1 at even L and A(1) at odd L.

For even L the unique-syndrome case is exactly the alternating base word (d constant). If d is not constant, any opposite-label pair is a realizable 2-seam support. For odd L there are at least L possible syndromes (all singleton supports), and exactly L iff the linear parity-gauged word has at most two runs: three runs contain an alternating length-three subsequence and any ≤2 runs exclude one. The number of possible masks is not a function of aggregate syndrome parity.

## Sharp physical read budget (even L)

Distinguish the no-seam state (s_i=1−c_i everywhere) from any nonempty seam set by distinct, exact physical face reads, with c known. Let n_0,n_1 count the two labels d. The optimal worst-case cost, adaptive or fixed, is **min(n_0,n_1)**. Every nonempty support must hit both labels, so reading every site of the smaller class proves or disproves emptiness. For the lower bound, on the no-seam transcript any unqueried pair of opposite labels could be the exact two-seam support. Thus the queried sites must cover the complete bipartite graph between labels: at least min(n_0,n_1). If one label is absent, emptiness is automatic and no reads are required.

If both labels occur and a single erased read is allowed (no reread), the sharp adaptive and fixed worst-case physical query budget is L. Reading all L suffices since two differing sites cannot both be erased. For necessity on the no-seam transcript, erase the final read that would first complete one whole label class on the noiseless execution. No class can then be trusted complete except the other label class; to exclude the realizable seam pair involving the erased site and any unqueried opposite site, every site of that opposite class must be read. The erased class already cost its full size; total L. Two adversarial erasures or one unknown erroneous bit make the decision impossible even with every site read once, since empty versus a legal two-site support has distance2. This contrasts with S168's even sign table, where every pair is legal and the noiseless budget M−1, not a complete-bipartite vertex-cover budget.

## Exact replay

For L=3..11, all c and all binary seam words were tested against all spoke lifts; **5,592,384 (c,E) controls**, with multiplicity 0,1,2 exactly matching the theorem. Logic:
```js
let checks=0;
for(let L=3;L<=11;L++)for(let m=0;m<(1<<L);m++){
 let c=Array.from({length:L},(_,i)=>(m>>i)&1),d=c.map((v,i)=>v^(i&1));
 let got=new Map();
 for(let x=0;x<(1<<L);x++){
  let e=0,ok=true;
  for(let i=0;i<L;i++){
   let z=c[i]+((x>>i)&1)+((x>>((i+1)%L))&1);
   if(z===0||z===3){ok=false;break;}
   if(((x>>i)&1)===((x>>((i+1)%L))&1))e|=1<<i;
  }if(ok)got.set(e,(got.get(e)||0)+1);
 }
 for(let e=0;e<(1<<L);e++){
  let ids=[];for(let i=0;i<L;i++)if((e>>i)&1)ids.push(i);
  let want=0;
  if(!ids.length)want=L%2===0?2:0;
  else if(ids.length%2===L%2&&ids.slice(1).every((j,k)=>d[j]!==d[ids[k]]))want=1;
  if((got.get(e)||0)!==want)throw Error("mismatch");checks++;
 }
}
console.log(checks);
```

## Archive roots and current peer

- [March S26 / THM-052 circulant transfer](https://github.com/eliottcassidy2000/math/commit/109e9466881e3d97cc0eff7b5d3801676ac0a88c) uses reflection/reversal to pair alternating signs, with cancellation dependent on length parity. Here the parity gauge is equally exact, but needs named seam positions as well as parity.
- [March S116h depth-width carry obstruction](https://github.com/eliottcassidy2000/math/commit/e11da966cd2538635e38482ea1370cfc5109e58a) distinguishes multiplicity of admissible disjoint-cycle families from their depth. Our support polynomial separates number of seam marks from number of their physical placements: run lengths supply widths, alternating selection supplies admissibility. No transfer of the historical conjectures.
- [Binary repunit wheel one-run and alternating carry masses](https://github.com/eliottcassidy2000/math/commit/f268e3efcc866ecbf454353a1e9fa070a11e6da0) uses a cyclic two-state transfer with markedly different multiplicities at fixed histogram. Here cyclic closure also matters, but the inverse is exact via named seam alternation and has at most two lifts.
- [Kaczynski S168](https://github.com/eliottcassidy2000/each-problem/commit/1fc3a1cba7bdb246cb5dd5dd8e4ca62f6c4dce55) supplies the contrasting even square-table oracle; its two-site adversary is unrestricted, whereas a physical cone restricts it to opposite parity-gauged labels. The difference gives the exact smaller read tariff.

Next: combine physical cone syndrome codes across shared base cycles when the core marks are NOT known, and seek a global partial-cochain selector with literal triangle constraints rather than unrestricted parity equations.
