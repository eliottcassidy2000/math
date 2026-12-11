# The first three Hamming distances of the diamond-signature bank

2026-12-11. On a common labeled N-vertex board, differences of full diamond signatures have first positive weights **N−3, 2(N−4), and 2(N−3)** for N≥10. At the minimum the difference is a full star of a triple. At the second distance it is the XOR of the stars of two triples sharing two vertices; at the third it is the XOR of two stars whose supports are disjoint. Every listed shape occurs as an actual difference between two tournaments. This concerns the full labeled four-set bank, not the recovery of a tournament's invisible Ferrers choices inside a signature fiber.

## 1. General simplex statement

Let a binary word c on the k-subsets of an n-set satisfy the parity check Σ_(Q⊂S, |Q|=k)c(Q)=0 on every (k+1)-set S. A star of a (k−1)-set T is the indicator that T⊂Q. Such stars satisfy the checks. This places the bank inside the usual [complete-simplex coboundary code](https://jacodesmath.com/index.php/jacodesmath/article/download/105/95/#page=8). We use only its local parity relation, not any formula for its full weight enumerator.

Put M=n−k. For k≥2 and M≥2 the minimum is M+1, attained exactly by stars, and the second distinct weight is 2M, attained exactly by sums of two stars with centers intersecting in k−2 elements. For k≥3 and M≥6 the third distinct weight is 2M+2, attained exactly by sums of two stars with disjoint supports. We prove the shape claims as well as the weights.

Fix Q in the support. For each exterior vertex v let a_v be the k-bit vector with entry i equal to c((Q−i)∪{v}), indexed by i∈Q. Each a_v has odd weight by the parity check on Q+v. For an exterior pair v,w, let b_vw be the bits on (Q−{i,j})∪{v,w}, indexed by pairs {i,j}⊂Q. Each bit of b_vw adds one to coordinates i,j in its binary incidence vector. By applying the checks to (Q−i)∪{v,w}, that incidence vector is precisely a_v+a_w. Thus
    wt(c) ≥ 1 + Σ_v wt(a_v) + (1/2) Σ_(v<w) wt(a_v+a_w).
The lower bound uses disjoint packets: 0, 1, or 2 exterior vertices, with supports containing more ignored. For a nonzero incidence vector of weight two, the unique one-edge realization is its two indicated vertices.

## 2. Minimum and second weight

If some supported Q sees at least two different exterior vectors, there are at least M−1 unequal pairs, each contributing at least one in the bound. Therefore the word weighs at least 2M. If all exterior vectors are equal but have weight at least three, the word weighs at least 1+3M>2M.

Otherwise every supported Q sees one uniform unit vector. Its unit index i determines a full star centered at Q−i, contained in the support. Two different such stars cannot meet: their centers would have union of size k and then at this common supported Q each exterior vertex would see at least two nonzero coordinates. Consequently the word is a disjoint union of full stars in this case. The minimum and its classification follow.

If the weight is 2M, choose a supported Q with differing vectors. Equality in all terms requires unit vectors, with M−1 identical and one outlier; for M=2 either exterior vertex can be described as the outlier. Let i be the common label, j the outlier label, and w its vertex. The only nonzero double-exterior bits are the single-edge realizations of {i,j} for pairs involving w and another exterior vertex. No higher-exterior bits remain. This is exactly the XOR of the stars centered at Q−i and (Q−{i,j})∪{w}. Conversely those stars always overlap in one k-set and give weight 2M.

## 3. Third weight for M≥6

Suppose a word has weight at most 2M+2 but is not one star. If every supported Q has a uniform unit exterior vector, the word is a disjoint union of stars, so the only remaining possibility in this range is two disjoint stars. Otherwise choose a supported Q with a nonuniform exterior pattern; the uniform heavier case already exceeds 2M+2. If the largest class of identical exterior vectors has at most M−2 members, the number of unequal pairs is at least 2(M−2). That forces weight ≥3M−3≥2M+3, so there is just one outlier.

If any exterior vector has weight at least three, the only case within budget is a single weight-three outlier, whose support contains the common unit index i. The other two indices j,l in the outlier determine the unique one-edge realization for each differing pair. This is the XOR of the stars of Q−i and (Q−{j,l})∪{w}, now with disjoint supports, and weight exactly 2M+2.

If all vectors are units, compare with the second-weight word constructed from the same common and outlier labels. Above the minimal weight 2M there are at most two extra nonzero bits. A double-exterior packet of minimal size zero contributes exactly its excess to the difference from that comparison word. A packet of minimal size one that uses more bits contributes at most three times its excess, since one old bit and all replacement bits suffice; a packet of size one is uniquely forced. Higher-exterior support contributes its full size as excess. Thus a nonzero difference from the comparison word has weight at most six. It is itself a cocycle, so the minimum M+1≥7 rules this out. The third shape classification follows. For k≥3 disjoint stars exist, giving attainment.

In the second case the intersection of all supported k-sets recovers the shared (k−2)-set. Removing that intersection leaves the edge set of the complete bipartite graph K_(2,M); this distinguishes the two centers up to swapping, except for the equal sides when M=2. At third weight, the dominant exterior label for each Q in the support identifies which star owns Q: the other star can influence at most one exterior vertex, since its center is not contained in Q. Consequently distinct difference vectors at the first three positive weights, for M≥6, have counts
    binom(n,k−1),  binom(n,k−2)·binom(M+2,2),
    binom(binom(n,k−1),2)−binom(n,k−2)·binom(M+2,2).

## 4. Diamond realization

For the diamond bank use k=4. The diamond bit of a four-tournament is the parity of its cyclic triples. Thus it is a coboundary and satisfies the five-set check, as in the [rail diamond and Ferrers observer](shannon_rule30_rail_diamond_ferrers_fibers_20261211.md). A star of any designated triple is realized by taking a transitive order with those labels consecutive and reversing the edge over the middle label. That makes exactly the designated triple cyclic and no other. Comparing two such boards realizes every two-star XOR described above. Thus the cocycle lower bounds and shape classifications apply without treating every cocycle as realizable by a single tournament. The counts refer to distinct difference vectors, not to the number of realizing tournament pairs. For comparison the [other switching observer](riemann_tournament_signed_switching_cycle_syndrome_artin_20261211.md) also separates a visible binary syndrome from the invisible representative.

## Replay

Exhaust the small cocycle code by Gray-walking the independent stars whose centers avoid an anchor, and check the two-star cardinality for two third-weight examples. The general proof does not depend on those cutoffs.

```js
function choose(n,k,start=0){
 if(!k)return [[]];
 const out=[];for(let i=start;i<=n-k;i++)for(const r of choose(n,k-1,i+1))out.push([i,...r]);
 return out;
}
const p32=x=>{x-=x>>>1&0x55555555;x=(x&0x33333333)+(x>>>2&0x33333333);return (((x+(x>>>4))&0x0f0f0f0f)*0x01010101)>>>24;};
const pop=x=>p32(Number(x&0xffffffffn)>>>0)+p32(Number((x>>32n)&0xffffffffn)>>>0)+p32(Number((x>>64n)&0xffffffffn)>>>0)+p32(Number(x>>96n)>>>0);
const subset=a=>a.reduce((w,i)=>w|1<<i,0);
function stars(n,k,anchored=false){
 const F=choose(n,k).map(subset);
 return choose(anchored?n-1:n,k-1).map(subset).map(t=>F.reduce((w,s,i)=>(s&t)===t?w|(1n<<BigInt(i)):w,0n));
}
for(const [n,k] of [[6,4],[7,4]]){
 const B=stars(n,k,true), hist=[];let x=0n,g=0;
 for(let j=1;j<2**B.length;j++){
  const h=j^(j>>1);x^=B[31-Math.clz32(h^g)];g=h;
  const w=pop(x);hist[w]=(hist[w]||0)+1;
 }
 const m=n-k,s=choose(n,k-2).length*choose(m+2,2).length/(m===2?2:1);
 if(hist[m+1]!==choose(n,k-1).length||hist[2*m]!==s||hist.slice(1,m+1).some(Boolean)||hist.slice(m+2,2*m).some(Boolean))throw Error('census');
 console.log(n,hist[m+1],hist[2*m]);
}
for(const [n,k] of [[9,3],[10,4]]){
 const F=choose(n,k).map(subset),T=choose(n,k-1).map(subset);
 const B=T.map(t=>F.reduce((w,s,i)=>(s&t)===t?w|(1n<<BigInt(i)):w,0n)), R=new Set();
 for(let i=0;i<B.length;i++)for(let j=0;j<i;j++)if(p32(T[i]&T[j])<=k-3)R.add(B[i]^B[j]);
 const count=T.length*(T.length-1)/2-choose(n,k-2).length*choose(n-k+2,2).length;
 if(R.size!==count)throw Error('paired star duplication');
 console.log(n,count);
}
```
