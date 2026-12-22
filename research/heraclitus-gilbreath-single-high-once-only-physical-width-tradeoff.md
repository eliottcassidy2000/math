# Exact clean capacity and sharp linear width charge for once-only single-high recovery

Complement to [Shannon's arbitrary-t fresh-boundary theorem](https://github.com/eliottcassidy2000/math/blob/57ff0f961dafbe698fc44d9ef4b6f5e4cd94a1eb/research/shannon-gilbreath-all-lies-once-only-weighted-median-fresh-gap.md): its logarithmic upper bound allows long intervals. Here the physical maximum length w is restricted. The hidden object is one high among K ordered slots, and a paid report is binary interval membership; distinct physical intervals only. This is full-location recovery for the latent single-high register, not a prime-only apex lower bound.

For fixed t≥0 and 1≤w≤K/3, the worst-case adaptive count M(K,w,t) obeys

- if t≥1 and w<2t, no finite budget succeeds;
- if w≥max(1,2t),
```
ceil((t+1)(K−1)/w) ≤ M(K,w,t)
                      ≤ (t+1)K/w + O_t(log(w+1)).
```

In particular for fixed width the exact leading coefficient is (t+1)/w; the logarithmic order for unrestricted width cannot hold there. The upper bound has no physical rereads. It is uniform in growing w under the stated condition.

## Clean exact capacity

Without lies the largest K recoverable in m reads of maximum length w is C_0=1 and

    C_m = C_(m−1)+min(w,2^(m−1)).

For the upper limitation the yes branch contains at most w candidates and at most 2^(m−1) possible decision leaves; the no branch is itself subject to the same capacity bound. This argument works even for scattered surviving sites. Attainment uses a contiguous initial block of min(w,2^(m−1)), binary search on the yes branch, and the same construction on the no suffix. No interval is queried twice. For h=ceil(log₂w), C_m=2^m up through m=h and C_m=2^h+(m−h)w thereafter. It is an exact count/width frontier, not a first-order estimate.

## Noisy lower bound and feasibility

Follow the all-no transcript until at most one candidate remains compatible with ≤t lies. To exclude a site under this transcript requires querying intervals containing it at least t+1 times; one query covers at most w sites. Even if the final all-no answer has become impossible, it has a valid prefix up to that query and the other answer yields a valid terminal transcript at that depth. Thus at least ceil((t+1)(K−1)/w) queries occur on some legal transcript. Also the first two positions disagree on exactly w+1 reports in the entire length-≤w menu. If w<2t their answer vectors have intersecting t-lie neighborhoods, which defeats any distinct-read adaptive policy by following the common transcript.

For K≥3w, the full short-interval menu has minimum pair distance w+1. Take positions i<j in 0-based indexing. If j≤K−w, the w intervals starting at j and singleton i distinguish them. If i≥w−1, the w intervals ending at i and singleton j distinguish them. Otherwise the positions are more than w apart, and each lies in at least w intervals, with disjoint supports. The first two positions show equality (for w=1 every position has singleton support).

## Noisy upper bound: start with shifted partitions, then use a local reserve

For s=0,…,t partition the physical line into an initial length-s piece if s>0, then w-blocks, then a last short block if necessary. These t+1 partitions use distinct physical intervals, since s<w and K≥3w. Each slot has exactly t+1 witnesses. The total number of reads is (t+1)K/w+O_t(1). At least one reported positive block contains the true slot (the t lies cannot erase all t+1 affirmative answers). At most 2t+1 blocks report positive total.

Process these at most 2t+1 blocks. For a large block B, contract every possible location outside it to one extra virtual endpoint. On the line of |B| slots plus this sentinel, query membership of contiguous arcs, using the representative not containing the sentinel (invert its complement's report if needed). It is a physical interval inside B, hence has length ≤w. Any two logical circular endpoints have at most two physical aliases. Shannon's weighted-median proof works unchanged in asymptotic order with O_t(log w) previously spent physical intervals prohibited: its early-prefix rounding error remains O_t(m^{t+1}) for m=O_t(log w), and after its initial O_t(log m) steps the empty gap supplies Ω_t(m²) distinct physical lifts, more than the spent budget even after allowing for the factor-two aliasing. The sentinel at the virtual right endpoint does not obstruct the early prefix choices. On the surviving set use the same late weighted medians and fresh majority comparisons; the endgame identifies the true slot in B or certifies the sentinel (outside B) in O_t(log(|B|+1)) queries.

Only O_t(1) blocks are processed and each previously processed endgame contributes O_t(log w) unavailable intervals, so the robustness just described applies at every step. The initial shifted partitions contribute at most O_t(1) unavailable intervals wholly inside B (its length is at most w). A block of bounded length in a large w instance may not have enough internal short intervals for the noisy sentinel test; handle the bounded blocks together by collecting their at most O_t(1) sites and reading unused legal intervals that distinguish each pair of remaining candidates. Equivalently, for all sufficiently large w, process the long blocks first; if all exclude the true site, the remaining candidate set lies in the union of bounded blocks, whose size is bounded in t. For a small bounded block the previously used intervals *inside* it need not be the only forbidden choices: if all remaining candidates lie in bounded short blocks, for each pair collect any 2t+1 distinguishing physical intervals from the full width-w menu (already asked intervals are credited). Since the entire menu has the verified distance, this constant endgame suffices. If the sentinel procedure is run separately at multiple distinct large sizes, order large blocks from smaller to larger so previous unavailable intervals are O_t(log(|B|+1)). A bounded-size cutoff depending only on t makes the reserve lemma applicable above that cutoff; all smaller blocks are deferred as above. For bounded w the same pairwise readout over the union of positive blocks has O_{t,w}(1) cost, absorbed into O_t(log(w+1)) as there are only finitely many w below the selected cutoff.

This gives the upper bound and the width feasibility claim.

## Finite checks and three archive transfers

```js
let checks=0;
for(let w=1;w<=20;w++)for(let K=3*w;K<=3*w+8;K++){
 const E=[];for(let a=0;a<K;a++)for(let b=a+1;b<=Math.min(K,a+w);b++)E.push([a,b]);
 let mn=Infinity;
 for(let i=0;i<K;i++)for(let j=i+1;j<K;j++){
  let d=E.filter(([a,b])=>(a<=i&&i<b)!==(a<=j&&j<b)).length;mn=Math.min(mn,d);checks++;
 }
 if(mn!==w+1)throw Error([w,K,mn]);
 for(let t=0;t<w;t++){let A=[];for(let s=0;s<=t;s++){if(s)A.push([0,s]);for(let a=s;a<K;a+=w)A.push([a,Math.min(K,a+w)]);}
  if(new Set(A.map(x=>x.join())).size!==A.length||A.some(([a,b])=>b-a>w)||Array.from({length:K},(_,i)=>A.filter(([a,b])=>a<=i&&i<b).length).some(n=>n!==t+1))throw Error("partition");
 }
}
console.log(checks);
```

The 137,760 pair-distance checks and shifted-partition checks confirm the combinatorial part, not the asymptotic weighted rounding theorem, which is cited and adapted above.

- [The four cheap-rib wheel masses](https://github.com/eliottcassidy2000/math/blob/fd54a559dd4ee85d43db743d515bfed899dee28e/research/gilbreath_two_height_wheel_four_masses_all_screening_primes_20261214.md): the aligned block can have an invariant mass even when the underlying tape does not repeat. Here all shifted partitions give the same load t+1 without reusing physical intervals.
- [Erdős 50 largest-prime stars](https://github.com/eliottcassidy2000/math/blob/fd54a559dd4ee85d43db743d515bfed899dee28e/05-knowledge/results/erdos50_weighted_tangents_20261207/LARGEST-PRIME-STARS.md): isolating a named carrier and its local window is different from proving what lies inside the window. The first-stage positive blocks in this result only isolate the windows; the sentinel decoder does the remaining work.
- [Pascal-rise two-erasure feedback](https://github.com/eliottcassidy2000/math/blob/fd54a559dd4ee85d43db743d515bfed899dee28e/research/gilbreath-pascal-rise-clock-two-erasure-feedback.md): it charges the actual local length of a new terminal read rather than only the number of answers. The corresponding width obstruction here is the adjacent endpoint pair with only w+1 distinct possible witnesses. Announced erasures and silent lies remain different models.

No leading-wall or actual prime realization assertion.
