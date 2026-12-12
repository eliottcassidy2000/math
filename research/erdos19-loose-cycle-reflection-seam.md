# Erdős 19: close a loose cycle with a two-edge reflection seam

**Result.** A linear hypergraph on \(n\) vertices has an \(n\)-edge-coloring if its edges of size at least three form one loose cycle, with arbitrary edge sizes and any number of vertices outside the cycle. It also has one if those edges form any vertex-disjoint family of loose paths, and certain mixed families pack by cyclic cosets. Edges of size two need not satisfy any extra restriction. This is a different subclass from the repository's [one-center result](https://github.com/eliottcassidy2000/math/commit/0a74abdf71fb727b616499375978bab1423ef2d9). It does not settle the [all-orders challenge](https://conjectures.io/problems/erdos19-erdos-19); the [Annals proof](https://annals.math.princeton.edu/2023/198-2/p02) covers sufficiently large orders.

Here a loose cycle consists of \(k\ge3\) cyclically ordered edges \(E_i\), with only consecutive edges intersecting, in one vertex each, and the two neighbors of each edge meeting it at *different* vertices. Loose paths have the analogous linear order, allowing a single edge. Vertices outside these edges may participate in ordinary edges.

## Reflection coloring

Give the vertices the distinct labels of \(\mathbb Z/n\). Color each ordinary pair \(xy\) by \(x+y\). A large edge \(E\) with reflection \(c-E=E\) can take color \(c\): at any \(x\in E\), the only ordinary counterpart in that round would be \(c-x\), either itself or a vertex of \(E\). Both are unavailable as ordinary neighbors, the second by linearity. Thus it suffices to make the reflections of intersecting large edges have different colors. Singleton edges can be assigned any remaining colors at their vertex, as long as its total degree does not exceed \(n\); this is automatic in the clique-cover dual (and for simple linear hypergraphs).

A closed integer interval \([L,R]\), taken modulo \(n\), uses color \(L+R\). In a family of loose paths, give each path a separate integer segment and make consecutive intervals meet only in their shared endpoint. Adjacent reflection colors differ by the sum of the two interval lengths in **steps**, a positive integer \(<n\). All labels not used in large edges are available to the other vertices.

## The loose cycle, including odd slack

Put \(s_i=|E_i|\), \(m=\sum_i(s_i-1)\), \(p=n-m\). A cycle with \(p=0\) is made by placing closed intervals consecutively on the circle of \(n\) labels with shared endpoints, including the last endpoint \(n\equiv0\).

If \(p\) is even, enlarge any one interval by \(p\) steps, deleting \(p/2\) symmetric pairs of interior labels from that edge. If \(p\) is odd and some \(s_i\) is even, enlarge that interval and delete its midpoint and \((p-1)/2\) symmetric pairs of interior labels. These removed labels belong to the outside vertices. This preserves endpoints, reflection, and distinctness of the colors of neighboring intervals: the color gap in either case is the sum of the adjacent arcs' step lengths, strictly between \(0\) and \(n\).

The remaining case is \(p\) odd and **all** \(s_i\) odd. In an anchored integer chart replace the first two intervals, of sizes \(a,b\), by
\[
 E_1=[0,a+1]\setminus\{1,a\},\qquad E_2=[a,a+b-1].
\]
These have sizes \(a,b\), intersect only at \(a+1\), and have exterior sockets \(0,a+b-1\). Reflection colors are \(a+1,\,2a+b-1\), so their gap is \(a+b-2\). Label \(1\) is free: this gadget absorbs exactly one outside vertex. The other \(p-1\) outside labels are absorbed symmetrically by any of the at least one remaining standard intervals. The remaining arcs run from \(a+b-1\) to \(n\), as the gadget consumed \(a+b-1=(a-1)+(b-1)+1\) steps.

At the join into the gadget, a final standard arc of \(h\) steps has color \(-h\) when lifted to end at \(0\); the gap to the first edge is \(h+a+1<n\) because \(n\ge h+a+b-1\), \(b\ge3\). At the exit, a standard arc of \(h'\) steps starting at \(a+b-1\) has gap \(b-1+h'<n\). Internal standard joins are unchanged. The minimum instance (three triples, one outside vertex) has edges \(\{0,2,4\},\{3,4,5\},\{5,6,0\}\) on \(\mathbb Z/7\), with colors \(4,1,5\).

## Coset gluing

A disjoint family of charts may occupy disjoint cosets of cyclic subgroups of \(\mathbb Z/n\), even of different orders. For a coset \(r+d\mathbb Z/n\) of size \(n/d\), lift a local label by \(x\mapsto r+dx\) and a local color by \(c\mapsto 2r+dc\). The lifted edge is closed under precisely the reflection needed in the ambient sum schedule, regardless of the ordinary edges between cosets. Every color in the lifted chart is distinct exactly when its local values were distinct, and large edges in different charts are disjoint. This gives a recursive packing option when the subgroup capacities fit, not a claim for arbitrary multiple cycles.

Three archived ingredients have different roles: [the one-center sum schedule](https://github.com/eliottcassidy2000/math/commit/4acf5bb9ba1cc13c6321e6430d3c6941d8a48f95) gives the local round rule, [the marked overlap study](https://github.com/eliottcassidy2000/math/commit/46ff184b64c0099c171ba4277f356b08a5ecce0c) suggests checking joins rather than requiring all rounds distinct, and [the Fermat palette](https://github.com/eliottcassidy2000/math/commit/1c30ce8fb435363836295b3fd1a3651fc34eef83) motivates propagation across affine fibers. None supplies the parity seam or an absolute arithmetic object. A useful next test is two loose cycles at prime order, where there are no nontrivial proper cyclic subgroups.

## Exact replay

The script checks the worst ordinary-pair filling (include every pair not already covered by a large edge). It verifies reflection closure, linearity, and all incident colors on 48,960 cycle charts, 14,769 two-path charts, and four mixed coset boards.

```js
const range = (l,r) => Array.from({length:r-l+1},(_,i)=>l+i);
const mod = (x,n) => (x%n+n)%n;
function padBlock(lo,s,p) {
  const hi=lo+s+p-1, holes=new Set();
  for(let j=1;j<=Math.floor(p/2);j++) {
    holes.add(lo+j); holes.add(hi-j);
  }
  if(p%2) {
    if((lo+hi)%2) throw Error("no midpoint");
    holes.add((lo+hi)/2);
  }
  return {hi, c:lo+hi, e:range(lo,hi).filter(x=>!holes.has(x))};
}
function cycle(s,p) {
  const n=s.reduce((a,x)=>a+x-1,p);
  let blocks=[], lo=0, i=0, t=0;
  if(p%2 && s.every(x=>x%2)) {
    const [a,b]=s;
    blocks.push({c:a+1,e:range(0,a+1).filter(x=>x!==1 && x!==a)});
    blocks.push({c:2*a+b-1,e:range(a,a+b-1)});
    lo=a+b-1; i=t=2; p--;
  } else if(p%2) {
    t=s.findIndex(x=>x%2===0);
  }
  for(;i<s.length;i++) {
    const block=padBlock(lo,s[i],i===t?p:0);
    blocks.push(block); lo=block.hi;
  }
  if(lo!==n) throw Error("wrong cycle length");
  return {n,blocks};
}
function pathForest(groups,p=0) {
  let lo=0,blocks=[];
  for(const group of groups) {
    for(const s of group) {
      const block=padBlock(lo,s,0);
      blocks.push(block); lo=block.hi;
    }
    lo++;
  }
  return {n:lo+p,blocks};
}
function verify(n,blocks) {
  const busy=Array.from({length:n},()=>new Set()), covered=new Set();
  const mark=(x,c)=>{
    if(busy[x].has(c)) throw Error("conflicting colors");
    busy[x].add(c);
  };
  for(const {c,e} of blocks) {
    const s=e.map(x=>mod(x,n)), set=new Set(s);
    if(set.size!==s.length || s.length<3) throw Error("bad edge size");
    for(const x of s) {
      if(!set.has(mod(c-x,n))) throw Error("bad reflection");
      mark(x,mod(c,n));
    }
    for(const x of s) for(const y of s) if(x<y) {
      const k=x*n+y;
      if(covered.has(k)) throw Error("nonlinear");
      covered.add(k);
    }
  }
  for(let x=0;x<n;x++) for(let y=x+1;y<n;y++) if(!covered.has(x*n+y)) {
    mark(x,mod(x+y,n)); mark(y,mod(x+y,n));
  }
}
let a=0,b=0,c=0;
function tuples(k,values,prefix,done) {
  if(!k) return done(prefix);
  for(const x of values) tuples(k-1,values,[...prefix,x],done);
}
for(let k=3;k<=6;k++) tuples(k,[3,4,5,6],[],s=>{
  for(let p=0;p<=8;p++) {
    const {n,blocks}=cycle(s,p); verify(n,blocks); a++;
  }
});
for(let k=2;k<=6;k++) tuples(k,[3,4,5],[],s=>{
  for(let j=1;j<k;j++) for(let p=0;p<=2;p++) {
    const {n,blocks}=pathForest([s.slice(0,j),s.slice(j)],p);
    verify(n,blocks); b++;
  }
});
for(let n of [24,36,48,60]) {
  const parts = [[0,2],[1,4],[3,4]].filter(([r,m])=>n%m===0);
  if(parts.length!==3) continue;
  const blocks=parts.flatMap(([r,m])=>{
    const local=cycle([3,3,3],n/m-6);
    return local.blocks.map(({c,e})=>({c:2*r+m*c,e:e.map(x=>mod(x,local.n)*m+r)}));
  });
  verify(n,blocks); c++;
}
console.log(a,b,c); // 48960 14769 4
```
