# Four-corner carry, three-block recovery, and a quadratic sum–product class

**PROVED (restricted class); FINITE-EXACT replay.** A recursive radix chart preserves integer sums and products long enough for two different readouts of a pair to complement one another. On fixed block factorizations, three changed blocks make the sum identify the entire pair. With at most two changed blocks the product has at most two unordered preimages. In particular, for arbitrarily many blocks and any subset of the chart,
\[
 |A+A|+2|AA|\ge \binom{|A|+1}{2},
 \qquad
 \max(|A+A|,|AA|)\ge |A|(|A|+1)/6.
\]
This is a structured case of the [Erdős #52 sum–product target](https://www.erdosproblems.com/52), not a result for arbitrary integer sets. The same chart also makes the precise limitation of its three-term-progression projection visible.

## 1. Literal carry chart

Let \(P\) range over nonnegative multiaffine integer polynomials in \(k\ge1\) variables; bound its coefficients by \(H\ge1\). Set \(x_i=B^{3^i}\), \(0\le i<k\), for an integer \(B>\max(2H,2^k H^2)\). Write \(a(P)\) for evaluation at these points. Degree vectors in \(\{0,1,2\}^k\) occupy different radix places. Each coefficient of a product is at most \(2^k H^2\), because specifying an exponent vector leaves two assignments at each coordinate with exponent one. Thus evaluation injects on the polynomials, separately on their sums and on their products, including repeated pairs. It also detects \(P+Q=2R\) without ambiguity.

The basic recursive split is \(P=P_0+x_iP_1,\ Q=Q_0+x_iQ_1\). Its four product corners are \(P_0Q_0,P_0Q_1,P_1Q_0,P_1Q_1\); their diagonal and off-diagonal products agree. The middle radix place sees the sum of the two mixed corners. On the square face \(P=Q\), those corners coincide and the middle term is doubled. The associated triangle has exact square identity
\[
 (P+Q)^2=(P-Q)^2+4PQ.
\]
At positive real evaluations its legs are \(|P-Q|\) and \(2\sqrt{PQ}\), not independently recoverable from the hypotenuse. This extends the quotient/remainder-and-cross-terms reading in the [bucket tetrahedron](https://github.com/eliottcassidy2000/math/commit/e6309c907893b6700088eddaf1cd533c2e34bcb0). Here the large-base sections carry actual digits. Changing the source's absorption operation from max to lcm would be a different law and is not needed. The abstract operation labels alone do not ensure a quadratic result.

## 2. Products: how independent exchanges compose

Temporarily let \(P,Q\) have constant term one and depend on every variable, without asking that their factorizations use the same partition. Factor them irreducibly over \(\mathbf Q[x_0,\ldots,x_{k-1}]\), normalizing each factor to constant term one. Each variable occurs in precisely one factor of either operand since degrees in that variable add. In the multiset of all factors of \(PQ\), make a vertex for each occurrence and join the two occurrences containing each variable. Parallel edges are harmless. The given \(P,Q\) supply a bipartition with one color per operand.

Every full-variable, normalized multiaffine factorization of \(PQ\) into two operands corresponds to a proper two-coloring of this graph, by unique factorization. Each component can flip independently. A component is *active* if its two side products differ. Components use disjoint variable sets. Consequently different choices on active components yield different ordered pairs: restrict to one component by setting all other variables to zero. With \(c\) active components there are exactly \(2^{\max(c-1,0)}\) unordered decompositions among all normalized multiaffine polynomials. In a prescribed digit chart there are at most that many, since the new polynomials may violate the digit bounds or the selected family. If the graph is connected the unordered factorization is unique, even when neither operand is irreducible. For example, partitions \(12|3\) and \(1|23\) give one connected overlap.

Now fix a partition into nonempty blocks \(I_1,\ldots,I_t\). Require every row \(P=\prod_i P_i\) to have local factors irreducible over \(\mathbf Q\), depending on every variable in their own block and normalized to \(P_i(0)=1\). For two rows differing in \(d\) blocks the active components are precisely those \(d\) blocks. Product equality preserves \(d\). In particular, a pair with \(d\le2\) has at most two unordered preimages in the chart. The local irreducibility can be replaced by the condition that the admissible normalized factors in each block have unique unordered pair products within that block.

## 3. Sums: a third block fixes the component signs

Keep the fixed partition and normalization. The sum \(S=P+Q\) reveals the one-block sections \(S_i=P_i+Q_i\) and the two-block sections \(S_{ij}=P_iP_j+Q_iQ_j\) by setting external variables to zero. Put \(D_i=P_i-Q_i\). Coefficient vectors of disjoint blocks have the identity
\[
 2S_{ij}-S_iS_j=D_i\otimes D_j.
\]
If at least three blocks differ, the nonzero pair tensors identify all changed blocks. In three such blocks choose a nonzero coefficient of each difference. The three pair products \(d_i d_j,d_i d_\ell,d_jd_\ell\) fix \(d_i^2\) by division. Choosing one sign fixes the entire difference vector in each other block via a pair tensor, after which a second block fixes the rest of the first one. The lone other sign is a global swap. The sections \(S_i\) then reconstruct the unordered pair, within the entire normalized fixed-partition family, not just pairs known in advance to differ in three blocks.

The cutoff cannot be changed to two just from normalization: in the chart with local factors \(1+a x,1+b y\), the pairs of parameter rows \(\{(6,7),(4,3)\}\) and \(\{(7,6),(3,4)\}\) have the same sum but distinct products. Two blocks give a product of differences, not their individual squared values. Conversely, the product fibre of size \(2^{t-1}\) is attained when every block has two choices and all cross-swaps are admitted. The sum recovers that pair once \(t\ge3\).

Partition the \(\binom{n+1}{2}\) unordered pairs with repetition into \(d\ge3\) and \(d\le2\). Count the first by distinct sums, and the second at a cost of at most two per product. This proves the asserted quadratic bound with no dependence on the number of blocks or size of the coefficients. For any row family where pairs with \(d\le2\) are \(o(n^2)\), the sumset alone has \((1/2-o(1))n^2\) elements. For instance this holds on a full Cartesian family with \(t\to\infty\) and at least two choices per block: for a fixed row the fraction changing only in a prescribed pair of blocks is at most \(2^{-(t-2)}\), then sum over pairs of blocks.

## 4. Roth diagnostic: the same mixed face detects a false barycenter

Consider \(P+Q=2R\) with all three in the same normalized fixed-partition family (even without local irreducibility). The sections give \(S_i=2R_i\), \(S_{ij}=2R_iR_j\), so each \(D_i\otimes D_j=0\). Since the coefficients lie in characteristic zero, there cannot be two changed blocks. Conversely, a one-block progression lifts to a progression with all other blocks held fixed, provided the local midpoint is admitted. In particular the exact progression-free condition for a subset of the chart is that every coordinate fibre is locally progression-free. Unlike the sum–product conclusion, this does not force an unrestricted Roth density decrease: the chart is widely spaced, and its one-block fibres need a genuine density input. A useful next test is whether a common block normalization can be recovered on large pieces of irregular carry charts, or whether variable partitions destroy the barycenter restriction.

## Exact replay

Save the following block as a JavaScript file and run it with Node. All comparisons are integer-exact. Over \(k\le4\), the varying-partition bank checks 29,779 unordered pairs against the exact component count (largest fibre eight). The fixed-partition bank checks 35,122 unordered pairs and the same number of midpoint queries using four choices per axis, plus the two-block hostile witness.

```js
"use strict";
const chk=(b)=>{if(!b)throw Error("replay mismatch")};
const radix=65537n;
const pack=(coeff)=>coeff.reduce((z,c,i)=>z+BigInt(c)*radix**BigInt(i),0n);
const words=(k,h)=>k?words(k-1,h).flatMap(w=>Array.from({length:h},(_,i)=>[...w,i+1])):[[]];
const parts=k=>k?parts(k-1).flatMap(p=>[...p.map((_,i)=>p.map((a,j)=>i===j?[...a,k-1]:a)),[...p,[k-1]]]):[[]];
function row(k,p,t){
  let a=Array(3**k).fill(0); a[0]=1;
  for(const block of p){const b=a.slice();for(let j=0;j<a.length;j++)if(a[j])for(const i of block)b[j+3**i]+=a[j]*t[i];a=b}
  return {v:pack(a),p,t};
}
const push=(m,k,v)=>{if(!m.has(k))m.set(k,[]);m.get(k).push(v)};
function expected(x,y,k){
  const adj=Array.from({length:k},()=>[]);
  for(const b of [...x.p,...y.p])for(const i of b)adj[i].push(...b);
  const seen=new Set(); let changes=0;
  for(let i=0;i<k;i++)if(!seen.has(i)){
    const stack=[i],s=new Set([i]);seen.add(i);
    for(let j=0;j<stack.length;j++)for(const v of adj[stack[j]])if(!s.has(v)){s.add(v);seen.add(v);stack.push(v)}
    const key=r=>r.p.filter(b=>s.has(b[0])).map(b=>b.map(j=>j+":"+r.t[j]).join(",")).sort().join("|");
    changes+=key(x)!==key(y);
  }
  return 2**Math.max(0,changes-1);
}
let mixed=0, fixed=0, progressions=0, maxFiber=0;
for(let k=1;k<=4;k++){
  const rows=parts(k).flatMap(p=>words(k,2).map(t=>row(k,p,t)));
  chk(new Set(rows.map(r=>r.v)).size===rows.length);
  const m=new Map();
  for(let i=0;i<rows.length;i++)for(let j=i;j<rows.length;j++){const x=rows[i],y=rows[j];push(m,x.v*y.v,expected(x,y,k));mixed++}
  for(const g of m.values()){chk(g.every(z=>z===g.length));maxFiber=Math.max(maxFiber,g.length)}
  const a=words(k,4).map(t=>row(k,Array.from({length:k},(_,i)=>[i]),t));
  const sums=new Map(),prods=new Map(),center=new Set(a.map(x=>2n*x.v));
  for(let i=0;i<a.length;i++)for(let j=i;j<a.length;j++){
    const x=a[i],y=a[j],d=x.t.filter((v,h)=>v!==y.t[h]).length;
    const s=x.v+y.v;push(sums,s,d);push(prods,x.v*y.v,d);fixed++;
    chk(center.has(s)===(d<=1&&x.t.every((v,h)=>(v+y.t[h])%2===0)));progressions++;
  }
  for(const s of sums.values())if(s.some(d=>d>=3))chk(s.length===1);
  for(const p of prods.values())if(p.some(d=>d<=2))chk(p.length<=2&&p.every(d=>d<=2));
}
const z=(a,b)=>row(2,[[0],[1]],[a,b]).v;
chk(z(6,7)+z(4,3)===z(7,6)+z(3,4)&&z(6,7)*z(4,3)!==z(7,6)*z(3,4));
console.log({mixed,fixed,progressions,maxFiber});
```
