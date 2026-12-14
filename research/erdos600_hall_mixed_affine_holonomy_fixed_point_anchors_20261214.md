# Mixed affine Hall defects: a holonomy can anchor its own component

The [additive two-exterior algorithm](https://github.com/eliottcassidy2000/math/blob/1fba9aba472945f488611ae4c4926d55bc808f3a/research/erdos600_hall_affine_two_exterior_transport_decoder_20261214.md) does not carry unequal exterior magnitudes. The [finite holonomy chart](https://github.com/eliottcassidy2000/math/blob/29c0c21d27e7eb52d830e5d004c19228aebbfa91/research/ramanujan_hall_collatz_finite_holonomy_shadows_20261214.md) can recognize simultaneous affine faults, but recognition alone does not say how to retain their physical costs. The additional ingredient for exact leakage is this: an active cycle with nonunit slope can **supply an anchor by its fixed point**, even when no physical site is zero and no unary row vanishes on the component.

## A mixed transport theorem

Let z be h terminal variables; let n exterior variables be subject to rows with at most two exterior parents, with arbitrary terminal arity. On a two-exterior row, the vanishing equation defines an oriented affine transport \(x_v=a_e x_u+b_e(z)\), \(a_e\ne0\) rational and \(b_e\) a rational homogeneous linear form. All physical rows are charged by absolute value, and the source has positive weighted original \(\ell^1\) norm. Assume a set of k such rows can be marked so that the others have trivial affine holonomy, meaning the cycle maps are the identity for every z and for every value at the starting site. In the common switched chart after gauging these rows, let t vertices meet all remaining negative-slope rows (one endpoint per such row suffices, so t≤k). Put \(N=m+n+h+2+\text{input bits}\), where m counts physical rows.

There is an exact rational leakage algorithm with bit complexity
\[
 2^{O((h+t+1)k\log(k+2)+h)}\,N^{O(h+t+1)}.
\]
In particular, if the exterior slope signs can be switched to all positive, the algorithm is fixed-parameter in k for each fixed h. For signed faults with t allowed to grow it is not asserted FPT in k. Finding the minimum affine balance mark set itself is fixed-parameter in k without factorization; the exact optimizer may take longer. No fixed row arity on the terminal portion is required.

## 1. Transport noncommuting maps, and include fixed points

On each component of the unmarked graph use forest transport \(x_v=G_v(y_v;z)=s_v y_v+p_v(z)\), with \(s_v\ne0\). The transformed map on row e is \(G_v^{-1}\circ f_e\circ G_u\). It is the identity on every good row. Forest transport is a linear invertible change of combined (z,x) variables; it preserves all costs when written in the changed variables, including exterior physical source terms \(m_v|s_v y_v+p_v(z)|\). A physical zero is anchored by \(y_v=-p_v(z)/s_v\); a one-exterior zero row likewise produces a rational homogeneous anchor form.

Make a word bank W from all ordered products of any subset of the k marked rows, each used at most once with either orientation, including the empty word. Its size is at most \(\sum_{j=0}^k 2^j k!/(k-j)!=2^{O(k\log(k+2))}\). Its entries are affine maps \(y\mapsto a y+b(z)\). Keep the ordinary anchor forms just described. **Also keep the fixed point** \(b(z)/(1-a)\) of every bank map with \(a\ne1\). Transport every anchor in this combined list by every bank map, obtaining \(\mathcal A\). Its size is at most \((m+n+|W|+1)|W|\), allowing a redundant zero.

To prove coverage, use the [active-rank certificate](https://github.com/eliottcassidy2000/math/blob/f14076d184e6ffa0c631aa4c773aacae4a7ff978/research/erdos600_hall_sparse_exit_unequal_weights_tree_and_minor_certificates_20261214.md) with the weighted physical norm. At a suitable optimum, the vanishing physical coordinate and row forms have a one-dimensional joint nullspace before normalization. If some terminal is nonzero, take a component of its active two-exterior graph on all exterior sites. If it has a physical-zero or unary anchor, simply transport it along a simple active path. Otherwise, if a simple active cycle has slope not equal to 1, the value at a vertex of that cycle is its affine fixed point. This supplies an anchor and it can again be transported on a simple active path. Each simple cycle and each simple path uses each row at most once; the two respective bank words may reuse a row between them, which is allowed.

If neither kind of anchor exists in that component, all active cycle slopes there are 1. Transport any nonzero homogeneous perturbation on the component with z fixed: magnitudes follow the linear slopes, regardless of the affine intercepts. This respects all active equations and is independent of the optimizing ray, which has a nonzero terminal. This contradicts rank. It is enough to check simple cycle slopes because forest transport reduces homogeneous slope consistency to fundamental cycles, including two-edge parallel cycles. In particular, a translated cycle of slope 1 with nonzero intercept is never a fixed-point anchor: it gives a terminal equation, which the next step retains.

**Small counterexample to a zero/one-exterior-only anchor bank.** The two rows \(|u-v|\) and \(|u-2v+z|\) have optimum zero exactly on the line \(u=v=z\). At \(z=1\) there are no exterior physical zeros or one-exterior rows, but the loop carries \(y\mapsto 2y-z\) with fixed point z. An anchor-only enumeration begun at exterior zero instead generates only \(0,-1,1/2\) from the single faulty row in either direction, not 1. Treating a cycle which fixes one state as operator balance would also get this example wrong.

## 2. Pin the terminals, retain the opposite-sign charges

Pick the nonzero terminal subset and normalize a fixed one to 1 using the original global scaling/sign symmetry. Enumerate the terminal equations obtained by substituting \(\mathcal A\) into each physical-zero form and each exit form. The list is \(O(N(|\mathcal A|+1)^2)\) because every row has at most two exterior parents. At the optimizing choice of exterior forms all active constraints are included, and their restriction to z has only the one-dimensional ray by the same rank argument. Thus at most h−1 independent equations, plus the rooted normalization, produce the optimum's terminal values. Overlisting constraints does no harm: the evaluator below charges every original row on every candidate.

At pinned terminals, enumerate labels from \(\mathcal A(z)\) only for the t vertices covering negative slopes. A negative-slope row is then unary or constant and is **not** dropped. All remaining pairwise rows are positive weights times an absolute difference of positively scaled coordinates with an arbitrary fixed offset; this is Monge (positive scaling preserves order, and absolute value is convex). Minimize \(E-qM\) by the ordered-label cut on \(\mathcal A(z)\). Alternatively, apply [Hadamard's pinned-boundary orthant-LP algorithm](https://github.com/eliottcassidy2000/math/blob/3420eec97fcb08d343edffeaa353a9d90aa16961/research/erdos600_hall_affine_pinned_decoder_submodular_orthants_no_alphabet_20261214.md) to the remaining positive-slope graph, so no finite exterior alphabet is needed *after* these pins. That stronger evaluator does not enumerate the free terminals; the bank's role here is producing the unknown pin values by rank. For t=0 and h=1 Hadamard's direct solver already needs no balance assumption.

With all terminals zero, the maps are just signed scalar gains. Use a single nonzero coordinate as root, choose its transformed label 1, and use zero and the linear slopes in W as labels on a zero-row spanning tree of an optimum. The connected-support argument is the same dimension-one perturbation with zeros fixed (a two-exterior zero row cannot meet exactly one nonzero site when z=0). Enumerate roots and negative cover labels as above. When t=0 this branch instead has the usual magnitude LP, no gain restrictions. Terminal-nonzero and terminal-zero branches together suffice. All word, fixed-point and equation coefficients have polynomial rational bit length, as do optimum rays by determinant bounds. Rational separation bisection on trial q yields the exact ratio and a witness, even if a continuous pinned trial has an unbounded negative direction: the finite label formulation has a normalized optimal ray in at least one branch, and any negative certified physical trial is sound. The stated bounds follow from the sizes of W and \(\mathcal A\), and at most \(|\mathcal A|^t\) bad-end assignments per pin.

## 3. Finding a minimum mixed mark set

This is the [finite holonomy shadow](https://github.com/eliottcassidy2000/math/blob/29c0c21d27e7eb52d830e5d004c19228aebbfa91/research/ramanujan_hall_collatz_finite_holonomy_shadows_20261214.md) applied simultaneously in all terminal coefficient coordinates. Write the two orientations of every affine map as homogeneous rational matrices on (y,z). Choose a positive integer D divisible by all their entry denominators and by the numerators of the nonzero slopes in reduced form. Let C≥max(2,D) bound the maximum absolute row sum of the integral matrices D times either orientation. For a simple circuit of length j≤n, both its product times \(D^j\) and \(D^j I\) have entries of absolute value ≤\(C^n\). Take \(M=D(2C^n+1)+1\). All denominators and slopes are units modulo M, and a nonzero difference entry after clearing \(D^j\) has absolute value at most \(2C^n<M\), so survives. The modular affine group therefore recognizes *exactly the same* simple identity cycles, including after **any** combination of row deletions. No prime search or integer factorization is used.

Subdivide each row into a deletable row vertex and protect each original parent with k+1 identical twins as in the finite-shadow result. A set of at most k removed vertices leaves a representative of every original parent; it cannot pay once for all copies of an incident fault. [Group Feedback Vertex Set with group oracle](https://arxiv.org/abs/1310.2841) finds a minimum set by trying k in increasing order, in fixed-parameter time. Modular products and inverses have polynomial bit complexity. The marked rows are used to find the coordinate chart and the menu, not excised from the leakage objective.

The distinction is exact: an affine loop fixing one state is a potentially useful **anchor** for an optimizer, but only a loop acting identically can be deleted from the transport bookkeeping. Neither property resolves the extremal Erdős #600 problem.

## Replay

The following standalone exact replay compares the mixed bank (including the fixed-point forms) with all active-minor rays in 75 small instances, with positive and negative slopes. It also checks that the fixed-point-only example separated above cannot be found from zero anchors under its natural gauge.

```js
// BigInt exact replay: 2 exterior variables, 1 terminal.
const abs=x=>x<0n?-x:x, gcd=(a,b)=>b?gcd(b,a%b):abs(a);
function Q(a,b=1n){if(!b)throw Error('zero denom');if(b<0n){a=-a;b=-b;}const d=gcd(a,b);return [a/d,b/d];}
const add=([a,b],[c,d])=>Q(a*d+b*c,b*d), mul=([a,b],[c,d])=>Q(a*c,b*d), neg=([a,b])=>[-a,b], div=(a,[b,c])=>mul(a,Q(c,b));
const z0=Q(0n),z1=Q(1n);
const act=([a,b],x)=>add(mul(a,x),b);
const comp=(f,g)=>[mul(f[0],g[0]),act(f,g[1])];
const fx=([a,b])=>a[0]===a[1]?null:div(b,add(z1,neg(a)));
const inv=([a,b])=>[div(z1,a),div(neg(b),a)];
function words(maps){
  const res=[];
  function run(t,mask){res.push(t);for(let i=0;i<maps.length;i++)if(!(mask>>i&1))
    for(const s of [maps[i],inv(maps[i])])run(comp(s,t),mask|(1<<i));}
  run([z1,z0],0); return res;
}
const unique=a=>[...new Map(a.map(x=>[x.join('/'),x])).values()];
const cp=([a,b,c],[d,e,f])=>[b*f-c*e,c*d-a*f,a*e-b*d];
const maxRate=(a,b)=>!a?b:!b?a:a[0]*b[1]<=a[1]*b[0]?a:b;
function run(a,b,c,d){
  const rows=[[0n,1n,-1n],[-b,-a,1n],[-d,-c,1n]];
  const all=rows.concat([[1n,0n,0n],[0n,1n,0n],[0n,0n,1n]]);
  let exact=null,finite=null,noFixed=null;
  const rate=x=>{
    const L=[x[0][1],x[1][1],x[2][1]].reduce((a,b)=>a*b,1n);
    const t=x.map(([a,b])=>a*(L/b));
    const N=t.reduce((s,k)=>s+abs(k),0n);if(!N)return null;
    return Q(rows.reduce((s,r)=>s+abs(r.reduce((v,k,i)=>v+k*t[i],0n)),0n),N);
  };
  for(let i=0;i<all.length;i++)for(let j=i+1;j<all.length;j++)
    exact=maxRate(exact,rate(cp(all[i],all[j]).map(x=>Q(x))));
  const W=words([[Q(a),Q(b)],[Q(c),Q(d)]]);
  const A=unique(W.flatMap(w=>[act(w,z0),...W.map(fx).filter(Boolean).map(f=>act(w,f))]));
  for(const u of A)for(const v of A)finite=maxRate(finite,rate([z1,u,v]));
  const B=unique([z0,...W.map(f=>f[0])]);
  for(const u of B)for(const v of B)if(u.join()==z1.join()||v.join()==z1.join())
    finite=maxRate(finite,rate([z0,u,v]));
  if(exact.join()!=finite.join())throw Error('mismatch '+[a,b,c,d]);
  if(a===2n&&b===-1n&&c===1n&&d===0n){
    const ordinary=unique(W.map(w=>act(w,z0))); // zero-coordinate anchors only
    for(const u of ordinary)for(const v of ordinary)noFixed=maxRate(noFixed,rate([z1,u,v]));
    if(exact[0]!==0n||noFixed[0]===0n)throw Error('fixed point was not necessary');
  }
}
let count=0;
for(const a of [-2n,-1n,1n,2n,3n])for(const b of [-2n,-1n,0n,1n,2n])
for(const c of [-1n,1n,2n]){run(a,b,c,0n);count++;}
console.log(count+' exact active-minor comparisons; the fixed-point-only example is strict.');
```
