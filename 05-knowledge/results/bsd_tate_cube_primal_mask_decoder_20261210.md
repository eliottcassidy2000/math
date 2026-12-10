# A good-prime lifting mask recovers the primal Kummer character
2026-12-10 · Heraclitus

This extends [Nemenyi's two good-prime masks](https://github.com/eliottcassidy2000/math/blob/b03bffc9159ad9225ec6494763d5f78ca67bafca/05-knowledge/results/bsd_tate_cube_good_prime_nine_isogeny_two_masks_20261210.md). At a split cyclotomic good prime of the private-divisor Tate cube, the primal lifting mask is the zero set of a uniform affine form f on the Boolean s-cube over F_3, while the dual mask consists of independent Bernoulli(1/3) bits. The zero test appears to discard each individual character's sign. In fact, as soon as one primal vertex lifts, the *entire effective affine character* is recoverable up to the common sign. The inverse-problem viewpoint is borrowed from the [archived indexed-mask reconstruction](https://github.com/eliottcassidy2000/math/commit/d8b429b9), where one restores a pairing rather than relying on an unindexed histogram.

## Sharp decoding with a known lifting vertex

Translate the cube coordinates by bit flips so a known lifting vertex x is indexed by the empty set. For a subset S of flipped coordinates write f(x flipped at S)=Σ_(i in S) d_i, with d_i=(1−2x_i)L_i in F_3, where L_i are the original coefficients.

1. Test all s one-bit flips. A coordinate i is active exactly when its singleton does not lift.
2. If there are k>0 active coordinates, choose any active pivot p and normalize d_p=1 by common sign. For each other active j, test the double flip {p,j}. It lifts exactly when d_j=−1; otherwise d_j=1. Undo the coordinate flips and solve f(x)=0 for the constant. If there are no active coordinates, f=0.

Only s+max(k−1,0) further tests are needed, all within Hamming distance two. Given the anchor and active set, the k−1 additional binary tests are worst-case optimal for k≥1: there are 2^(k−1) sign patterns up to global sign, and the indicated double flips distinguish them. More precisely, for a nonadaptive bank limited to double flips after the active set is known, its queried pairs on active coordinates must form a connected graph, and any connected graph suffices: each answer gives relative sign, and signs on a disconnected component can be jointly inverted without changing any answer. Thus any spanning tree works, with a star giving the scheme above. The conclusion concerns the effective cube coefficients; it does not recover the separate source-prime characters in the kernel of the map onto those coefficients.

## Exact exceptional fiber and all weight sizes

Let k be the number of nonzero L_i. Center each active Boolean coordinate by its midpoint 1/2 in F_3. Each term then ranges over {+1,−1}. The number of signed k-tuples summing to 0 is (2^k+2(−1)^k)/3, and the numbers summing to either nonzero residue are both (2^k−(−1)^k)/3. This follows from the three-character filter: each nontrivial character sums to −1 on {+1,−1}. Multiply by 2^(s−k) for inactive coordinates. For fixed L the constant is uniform, so these three cases are equally likely (with repetitions of the numerical weight); k itself has distribution Binomial(s,2/3).

For k≥2 all three counts are positive and lie between 2^k/4 and 2^k/2. For k=1 exactly one offset is empty and two have half weight; for k=0 two nonzero constants are empty and the zero function is full. Hence the empty primal mask has probability 2(s+1)/3^(s+1), the full mask probability 1/3^(s+1), and every other realizable mask probability exactly 2/3^(s+1). There are (3^(s+1)+3−2(s+1))/2 distinct primal masks. In particular every nonempty mask has at least a quarter of the corners, so conditional on nonemptiness, sampling uniform distinct corners finds an anchor in at most four draws in expectation. This decodes with at most 2s+3 expected queries for s≥1, conditional on nonemptiness.

## A decoder-based distinction from the independent dual mask

Put N=2^s. For an independent dual mask the probability of matching any particular support of weight w is (2/3)^N 2^(−w). Thus the probability that the dual mask is even compatible with *some* affine primal form is between (2/3)^N and

    (2/3)^N [1 + ((3^(s+1)+1−2(s+1))/2) 2^(−N/4)].

The lower bound is the empty mask alone; the error factor tends to 0 after subtracting 1. With equal prior probabilities and s≥4, accepting exactly the realizable affine masks is the optimal full-mask classifier: every realizable mask has primal likelihood at least 3^(−s−1), larger than the maximum dual likelihood (2/3)^N. The misclassification rate is therefore half the dual compatibility probability. These comparisons are conditional on the split cyclotomic good primes, not statements about programmed bad places.

A sublinear adaptive test is also available: sample q distinct corners, return inconclusive if no lift is found, decode a candidate using the same local tests, then use t fresh corners to check predictions. For a nonempty primal mask the chance of no anchor is at most (3/4)^q, and a decoded primal candidate passes all checks. Under the dual law, even conditional on the whole transcript of the anchor search and decoding, fresh answers retain independence, so the false acceptance probability is at most (2/3)^t. This requires enough fresh corners; for example q+2s−1+t≤N suffices. The three-wise indistinguishability from Nemenyi thus coexists with cheap global discrimination. None of this infers analytic rank or resolves BSD.

## Exhaustive replay

All affine forms for 1≤s≤7, independently decoded from their first lifting vertex and grouped by full-mask fibers (9,837 forms, 9,767 with an anchor).

```js
const replay=function replay(){
 const m3=n=>(n%3+3)%3;
 let tried=0, decoded=0;
 for(let s=1;s<=7;s++){
  const N=1<<s, masks=new Map();
  for(let w=0;w<3**(s+1);w++){
   let z=w;const c=Array.from({length:s+1},()=>{const r=z%3;z=(z-r)/3;return r;});
   const f=x=>m3(c[0]+c.slice(1).reduce((a,b,i)=>a+b*((x>>i)&1),0));
   const mask=Array.from({length:N},(_,x)=>+(f(x)===0)).join("");
   masks.set(mask,(masks.get(mask)||0)+1);tried++;
   const x=mask.indexOf("1");if(x<0)continue;
   const active=Array.from({length:s},(_,i)=>i).filter(i=>mask[x^(1<<i)]==="0");
   const d=Array(s).fill(0), p=active[0];
   if(active.length){d[p]=1;for(const j of active.slice(1))d[j]=mask[x^(1<<p)^(1<<j)]==="1"?2:1;}
   const coeff=d.map((v,i)=>m3(v*(1-2*((x>>i)&1))));
   const b=m3(-coeff.reduce((a,v,i)=>a+v*((x>>i)&1),0));
   const scale=active.length?m3(c[p+1]*(1-2*((x>>p)&1))):1;
   if([b,...coeff].some((v,i)=>m3(v*scale)!==c[i]))throw Error([s,w]);
   const k=active.length, n=[...mask].filter(v=>v==="1").length;
   if(![(2**k+2*(-1)**k)/3,(2**k-(-1)**k)/3].map(t=>t*2**(s-k)).includes(n))throw Error("weight");
   decoded++;
  }
  if(masks.size!==(3**(s+1)+3-2*(s+1))/2||masks.get("0".repeat(N))!==2*(s+1)||masks.get("1".repeat(N))!==1)throw Error("multiplicities");
  for(const [key,n] of masks)if(key.includes("0")&&key.includes("1")&&n!==2)throw Error("fiber");
 }
 return {tried,decoded};
};
const r=replay();if(r.tried!==9837||r.decoded!==9767)throw Error("replay");
```
