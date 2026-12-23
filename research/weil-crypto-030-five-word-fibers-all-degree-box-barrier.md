# Five-word marginal fibers and the all-degree independent-box barrier
Session 030. [Pinned heading](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000030-fhe-from-sparse-lpn/README.md) only; pure finite combinatorics and asymptotic arithmetic.

**Theorem 1.** The complete 1/2-coordinate marginals of a five-element set of distinct b-ary words have fiber size at most two. Every double fiber is a four-word parity-tetrahedron exchange with ONE common marked word. Hence D5(b,k)=(b^k−8)D4(b,k) for b^k>=8 (zero otherwise), where D4 is session029's exact double-fiber count.

Proof. A singleton coordinate label determines its whole word using pair marginals. Remove it and apply the four-word theorem. Otherwise every nonconstant coordinate has a unique minority label of multiplicity2 and majority of multiplicity3. Group coordinates with the same 2-subset of word positions: two minority sets agree iff their intersection count is2. The remaining distinct minority pairs form an ordinary simple graph on five word positions. Distinct words mean all five vertex stars (as sets of named edges) are distinct. All intersection counts of named edges are recorded, i.e. the line graph with fixed edge names.

The following exact finite reconstruction lemma suffices: for any simple graph on five named vertices with distinct vertex stars, the set of five distinct stars is determined by its edge intersection graph up to at most two possibilities; if two, they have a common star. We verify this over all 2^10 labeled graphs by the explicit exhaustible clique decomposition below. The result totals 918 input graphs with distinct stars, 823 with one representation and 95 with two; disjoint representations=0. Because names are preserved, this includes possible line graph automorphisms, not just unlabeled graph reconstruction.

```js
const pairs=[];for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)pairs.push([i,j]);
let hist={},disjoint=0;
for(let g=1;g<1024;g++){
  const E=pairs.filter((_,i)=>g>>i&1),m=E.length;
  const stars=Array.from({length:5},(_,i)=>E.reduce((s,e,j)=>s+(e.includes(i)?1<<j:0),0));
  if(new Set(stars).size!==5)continue;
  const adj=Array.from({length:m},()=>Array(m).fill(-1));let z=0;
  for(let i=0;i<m;i++)for(let j=i+1;j<m;j++)if(E[i].some(x=>E[j].includes(x)))adj[i][j]=adj[j][i]=z++;
  const all=(1<<z)-1,cs=Array.from({length:z},()=>[]);
  for(let c=1;c<(1<<m);c++){
    const I=[];for(let i=0;i<m;i++)if(c>>i&1)I.push(i);
    if(I.length<2||I.length>4)continue;
    let bits=0,ok=true;
    for(let i=0;i<I.length;i++)for(let j=i+1;j<I.length;j++){
      const a=adj[I[i]][I[j]];if(a<0)ok=false;else bits|=1<<a;
    }
    if(ok)for(let i=0;i<z;i++)if(bits>>i&1)cs[i].push({c,bits,I});
  }
  const used=Array(m).fill(0),v=[];const sols=[];
  function rec(done){
    if(v.length>5)return;
    if(done===all){
      const w=v.slice();
      for(let i=0;i<m;i++)for(let j=used[i];j<2;j++)w.push(1<<i);
      if(w.length<4||w.length>5)return;
      if(w.length===4)w.push(0);
      if(new Set(w).size===5)sols.push(w);return;
    }
    let i=0;while(done>>i&1)i++;
    for(const q of cs[i]){
      if(q.bits&done||q.I.some(i=>used[i]>=2))continue;
      for(const i of q.I)used[i]++;v.push(q.c);
      rec(done|q.bits);v.pop();for(const i of q.I)used[i]--;
    }
  }
  rec(0);hist[sols.length]=(hist[sols.length]||0)+1;
  for(const w of sols)if(!w.some(x=>stars.includes(x)))disjoint++;
}
```

Why exhaustive: a star of degree at least2 is a clique in the line graph; every line graph adjacency must be covered exactly once because original edges share at most one endpoint. Every named graph edge belongs to exactly two vertex stars; the recursive count leaves its missing singleton endpoints forced, and at most one isolated vertex (empty star). Degree≤4 and distinct stars are enforced. Conversely every resulting five-star cover is a graph reconstruction: each named edge has two distinct endpoints, no parallel edges because adjacency covered once. Thus no non-graph covers were counted.

A common reconstructed star corresponds to an identical word. Delete it; the four-word theorem gives a double parity exchange. There cannot be two common words in a nontrivial pair, by the general minimum trade bound below. Conversely augment either side of any four-word double fiber by any word outside its union of eight addresses. Both five-word sets share marginals, and the fiber-size bound makes the marked extra word unique. This proves D5. Direct check: [{"b":2,"k":3,"ct":56,"hist":{"1":56},"ints":{}},{"b":2,"k":4,"ct":4368,"hist":{"1":4048,"2":160},"ints":{"1":160}},{"b":3,"k":3,"ct":80730,"hist":{"1":79704,"2":513},"ints":{"1":513}}].

**Theorem 2.** For t-wise marginals, two different sets with equal margins have at least 2^t words on each side of their symmetric difference. Proof by induction on t for signed difference f: at t=0 the total sum zero requires at least one positive unit. For t>=1 choose a varying coordinate on the nonzero support. Each fixed coordinate value slice has vanishing (t−1)-marginals, and there are at least two nonzero slices. By induction each such slice contributes at least 2^(t−1) positive units. (If support consists of one address, total sum cannot vanish.) This works over arbitrary finite alphabets.

**Theorem 3.** In every degree d>=4, a simple d-regular carrier with distinct additive-box edge names cannot have identical first floor(d/2) offset power sums at every vertex symbolically in independent coordinate labels. Let t=floor(d/2). Coefficients of power-sum polynomial of each degree j<=t give every j-coordinate marginal via the monomial using one selected variable per coordinate (coefficient j!). For d=4 and5 the fiber has at most two star sets; any simple d-regular graph has at least d+1 distinct stars. For d>=6, 2^t>d, so Theorem 2 says the fiber is singleton. This closes the all-degree symbolic barrier. It does not bar correlated orthogonal/number-theoretic charts.

**Arithmetic bridge.** For odd T and d odd factors T+u with |u|<=M=o(T^(1/(2(t+1)))), expansion in elementary symmetric coefficients e_j shows that lying in a common Andrica-width interval with P~T^d is equivalent to all first t offset moments equal (up to interpreting the forward direction as width o(sqrt P)). At the first differing e_j for j<=t the difference is a nonzero multiple of 2^j, with lower-order contribution o(T^(d−j)). This dominates 2sqrt P+1 (even d,j=t>=2 gives coefficient at least4; odd d yields an extra half power). Conversely matched first t moments imply matched e_1,…,e_t by Newton, leaving width O(T^(d−t−1)M^(t+1))=o(sqrt P). This is the lower-cutoff d-factor analogue, not a claim that the earlier ultra-rough triprime cutoff permits arbitrary d.

Gauss's quaternion charts deliberately correlate labels, so the all-degree obstruction explains why the independent-box method must change, not why higher-degree trades are impossible.

Roots:
- https://github.com/eliottcassidy2000/math/blob/main/research/weil-crypto-029-quartic-two-marginal-ferrers-obstruction.md
- https://github.com/eliottcassidy2000/math/blob/main/research/magic-square-five-variance-and-diagonal-repair-lattice.md
- https://github.com/eliottcassidy2000/math/blob/main/research/weil-crypto-028-petersen-binary-matching-syntheme-banks.md
- Gauss degree-four quaternion/offset moments: https://github.com/eliottcassidy2000/math/commit/1de0246f7e61a02e06470f6cb1fc5cd7bfd1c0f2
