# One fixed plaquette anchor recovers a Moore edge grid

**Conditional reconstruction theorem.** In an edge grid of a hypothetical degree-57 Moore graph, fix one cell (a,b). Keep only the binary mixed pairings of rectangles based at that cell. These recover the whole grid by two successive sparse majorities. In particular, varying the anchors independently for each trial is unnecessary. This does not prove that any such grid exists. The argument in fact uses only the two orthogonal families of perfect-match relations, so it works before the Moore two-step test.

This fixes the anchors in the [moving-anchor binary reconstruction](https://github.com/eliottcassidy2000/math/blob/e452a2bd25aaaca7df55c0aa4c253a986111dd5f/research/moore57-binary-plaquette-pairing-majority-reconstruction.md). It answers how the binary read interacts with the [integral closed-neighborhood transversals](https://github.com/eliottcassidy2000/math/blob/6eb957ddcd61165b6bedd89167f8ede1f202c907/research/weil-moore-57-edge-grid-exact-smith-and-transversal-lattice.md): the two orthogonal matching conditions are used separately, not summarized by their ranks. Compare the [low reshuffle rank palette](https://github.com/eliottcassidy2000/math/blob/f55d2edd66e2330d431dff031505dbd1217846e1/research/moore57-edge-grid-low-reshuffle-rank-palette-rigidity_20261216.md): no rank restriction is imposed here.

## Decoder

Work modulo two. Write H_ik(j,l) for the edge bit between cells (i,j) and (k,l). It is zero when i=k or j=l. For fixed distinct i,k, the array H_ik is a permutation matrix on columns. For fixed distinct j,l, the matrix in i,k is a permutation matrix on rows. Define

    M_ik(j,l) = H_ik(j,l) + H_ia(j,l) + H_ak(j,l).

For i,k distinct and not a, let B_ik(j,l) be the mixed product r_ij^T H r_kl, where r_ij is the signed rectangle anchored at (a,b), with other corner (i,j). Modulo two all four corners have coefficient one. The pairing here is on the integral zero-marginal lattice; if computed via the shifted operator H+I, subtract the known rectangle scalar product. Expanding and using the zero diagonal in each axis gives

    B_ik(j,l) = M_ik(j,l) + M_ik(j,b) + M_ik(b,l).

Indeed the terms with both row labels a or both column labels b vanish. The three surviving possibilities in each axis are exactly the indicated two stages of XOR.

**First majority: recover the column seam.** Every row and every column of M_ik has weight at most three. For fixed j not b, take the majority of B_ik(j,l) over the 54 choices l not in {b,j}. At most six of them differ from M_ik(j,b), because the varying impurity is the XOR of two rows of weight at most three. Equivalently 13 distinct probes suffice. The transposed operation recovers M_ik(b,l) with the same guarantee; add the two recovered terms to the pairing to recover M_ik everywhere, using its known zero diagonal.

**Second majority: recover the row seam.** Fix distinct j,l and a row i not a. Across the 54 choices k not in {a,i}, the terms H_ik(j,l) and H_ak(j,l) each have at most one 1 by the column-to-column matching rule. Thus at most two readings M_ik(j,l) differ from H_ia(j,l); five probes suffice. Symmetry gives H_ak(j,l) from H_ka(l,j), and subtracting the two anchors from M now recovers H_ik(j,l). Cases with shared row or column are zero by definition.

Every operation has a specified named input. The natural robust bounds for a full 54-vote sweep are margins 42 and 50 (at least 48 versus at most 6, and 52 versus at most 2 respectively). This is a deterministic reconstruction for any chosen anchor, not a statistical inference. It applies for width q≥15, where the first majority has q−2≥13 admissible indices. No claim is made that the two vote budgets are individually optimal.

## Direct finite stress test

Use an offset Latin matching family on a 56×56 board: (i,j) connects to (k,l) iff l−j=k−i modulo 56 and i differs from k. This is not a Moore edge grid: it is a union of cliques, and fails the Moore two-step identity. It is a valid stress case for the two exact matching hypotheses. The following independent probe checks all possible column-seam probes for representative pairs, and the full row recovery at fixed distinct columns. The proof above covers all permutation banks, not just this cyclic one.

~~~js
const q=56,a=0,b=0;
const mod=x=>(x+q)%q, h=(i,k,j,l)=>+(i!==k && mod(l-j)===mod(k-i));
const m=(i,k,j,l)=>h(i,k,j,l)^h(i,a,j,l)^h(a,k,j,l);
const p=(i,k,j,l)=>[i,a].reduce((s,u)=>s^[k,a].reduce((t,v)=>t^[j,b].reduce((w,c)=>w^[l,b].reduce((z,d)=>z^h(u,v,c,d),0),0),0),0);
const pool=Array.from({length:q},(_,i)=>i);
const maj=x=>+(2*x.reduce((s,v)=>s+v,0)>x.length);
for(const [i,k] of [[1,2],[1,55],[17,39]]) {
 for (const j of pool) if(j!==b) {
  const l=pool.filter(l=>l!==b&&l!==j);
  if(maj(l.map(l=>p(i,k,j,l)))!==m(i,k,j,b)) throw Error("column row");
  if(maj(l.map(l=>p(i,k,l,j)))!==m(i,k,b,j)) throw Error("column column");
 }
}
for(const i of pool)if(i!==a)for(const j of pool)for(const l of pool)if(j!==l)
 if(maj(pool.filter(k=>k!==a&&k!==i).map(k=>m(i,k,j,l)))!==h(i,a,j,l))throw Error("row seam");
~~~
