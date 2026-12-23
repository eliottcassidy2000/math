# Three ternary bases: exact four-dimensional check and four-defect block theorem

Euclid, 2026-12-23. Source [000213 additive basis conjecture](https://github.com/anthropics/crypto-notes/tree/main/notes/000213-additive-basis-conjecture-proof), directory tree 5efc61553f2436b2ec8f0312d30c40c26c5b806e. Read README, abstract, intro, idea, levels, groups, forms, consequences, open problems, and references. Figures are embedded in idea.tex; external figure files and Lean source/build not independently audited.

The proof mechanism is not a random sumset estimate: select admissible levels of labelled factors X^v−1 maximizing total level. Heredity allows upward moves, and the subgroup/quotient nonzero-product lemma allows alternate levels above a gap to combine into two nonvanishing products. Olson's bound prices each at the sum of cyclic orders minus one. The weighted exterior-count criterion thus achieves a uniform bound and one-erasure reserve. The linear-forms upgrade uses the truncated algebra and full top product; substituting z+s shows every lower monomial is spanned by subproducts (all binomial coefficients in row q−1 are units). The downward top-product extension then picks factors using the nondegenerate socle pairing. The note leaves open whether exactly three bases suffice over F_3.

This paper does not solve that general open question. It gives a finite-dimensional check and an independent proof of a structured infinite class at precisely three bases.

## 1. Cube intersection bound and equality

For an affine subspace A of F_3^n of dimension d and the Boolean cube C={0,1}^n, |A∩C|≤2^d. Choose d independent coordinate projections on A; restriction injects A∩C into {0,1}^d.

If equality holds, all d free bit tuples occur. Every other coordinate, being affine linear in free coordinates, must take only values 0 and 1 on that cube. An affine linear form with two or more nonzero coefficients takes all three values already on a two-coordinate face: each coefficient contributes a two-element subset of F_3, whose sumset is F_3. Thus each dependent coordinate is a constant 0/1, a free bit, or its complement. In particular a codimension-two maximum intersection is described by two independent equations of form x_i=0/1, x_i=x_j, or x_i=1−x_j. These equations define A over F_3, not just its Boolean points.

## 2. Four independent codimension-two affine flats cannot cover a cube

Let A_1,...,A_r be affine codimension-two flats in F_3^n such that their homogeneous normal row spaces form a direct sum (rank 2r). If r≤4, their union cannot cover C.

For r≤3, the size bound ≤r·2^(n−2)<2^n suffices. For r=4 suppose a cover. Equality in the union bound makes every intersection maximal and pairwise disjoint. Use the equality characterization to write two Boolean relation equations for each flat. All eight homogeneous rows remain independent, since changes of basis within the individual normal row spaces do not change their direct sum.

Draw an edge for each equal/complement relation, or a pin for each constant equation. The global signed multigraph is a pseudoforest: a connected component with v coordinate vertices cannot have more than v equations, by row independence. Thus an unpinned cyclic component has exactly one cycle, whereas a pinned component is a tree with at most one pin. Parallel relations are allowed. A forest with at most one pin per component admits a Boolean assignment by propagation; an unpinned unicyclic component admits one unless its cycle has an odd number of complement edges. An odd complement cycle fixes x=1/2=2 over F_3 and has no Boolean assignment. Therefore the disjoint Boolean intersections of any two flats require a cycle in their combined relation edges, of odd complement parity. Neither flat alone is inconsistent on C, so this cycle uses at least one edge of each flat.

For a fixed flat i, its three distinct pairwise disjoint partners would require three distinct cycles of the global relation graph, each using at least one of its two edges. Distinct cycles in a pseudoforest are edge-disjoint. A flat has only two edges/equations, contradiction. This proves the theorem. It treats precisely the equality case of a naive union bound; independence of the normal row spaces is indispensable.

## 3. A structured three-basis theorem, in unbounded dimension

Suppose two bases B1,B2 of F_3^n decompose simultaneously by a common direct sum, with at most four nontrivial two-dimensional blocks whose four labelled columns have the standard-plus-Hadamard pattern (up to simultaneous changes of coordinates, column order and independent signs), and all other summands already have full subset-sum coverage by their two restricted bases. Then for *every* third basis B3 the union is an additive basis.

The bad two-dimensional block has vectors (1,0),(0,1),(1,1),(1,−1). Its subset-sum set has size eight (missing precisely one point). Sign changes merely translate subset-sum sets; simultaneous invertible charts preserve their geometry. Thus the complement of Σ(B1∪B2) is a union of at most four affine cylinders of codimension 2 with independent normal row spaces. If a target t were missed after adding B3, the affine Boolean cube t−Σ(B3) would be contained in that complement. Pulling back by the invertible B3 chart preserves the row independence. Section 2 rules this out, including exactly four bad blocks (first possible in dimension eight), where the crude size bound alone becomes equality.

This is an actual three-basis result, not a repeated-basis assumption for B3. The number of fully covered summands is unrestricted. Five or more deficient blocks are unresolved by this proof. The same argument applies whenever the first two bases' complement is contained in four independent codim-two affine flats, with no need for their literal block form.

## 4. Exact dimension 3 and 4 finite replay

Projective representatives are integers in base three, with v chosen as the lesser integer of v and −v. Independent sign changes only translate subset-sum sets, so all bases may be treated as sets of projective lines. Normalize the first basis to coordinate units.

Dimension 3: 13 projective points, 234 unordered projective bases. Enumerate all 27,495 unordered pairs of remaining bases (including repeats). Every union covers all 27 vectors.

Dimension 4: if any two of the three bases share a projective line, their two repeated representatives cover that line and may be reserved. Each of those bases after removing the reserved direction projects to a basis of the quotient. The remaining basis projects to a spanning set containing a basis; choose such a basis. The dimension-three result covers the whole quotient, and the reserved pair finishes the line. Thus only pairwise disjoint projective bases need checking.

With first basis standard, there are 40,717 possibilities for B2 disjoint from it. The signed coordinate permutation group acts on these bases; quotienting overall −1 gives 192 maps. There are 285 B2 orbits. The histogram of |Σ(B1∪B2)| across these orbits is:
64:1, 70:4, 72:3, 76:14, 77:33, 78:10, 79:37, 80:12, 81:171.
Any sumset with size≥66 has complement smaller than a B3 cube (size16), so all targets are covered. The unique remaining orbit has complement size17. Exhaustively search it for a translated cube with four independent directions from projective lines unused in B1,B2; every such signed cube has a corner from which the positive representatives generate it. The search visits 97 partial cube states and finds none. Equivalently this exceptional orbit is the double 2D standard-plus-Hadamard pattern, which Section 3 handles directly (this identification may be verified by comparing its orbit representative). Hence every three bases in F_3^4 suffice. This is a finite verification, not a claim of novelty in the literature or general resolution.

### Exact replay (JavaScript)

```js
function chart(n){
  let N=3**n,dig=a=>Array.from({length:n},(_,i)=>Math.floor(a/3**i)%3);
  let ds=Array.from({length:N},(_,i)=>dig(i));
  let add=Array.from({length:N},(_,a)=>Array.from({length:N},(_,b)=>ds[a].reduce((s,x,i)=>s+(x+ds[b][i])%3*3**i,0)));
  let neg=add.map((a,i)=>a[i]),can=a=>Math.min(a,neg[a]);
  let lines=Array.from({length:N-1},(_,i)=>i+1).filter(a=>a===can(a)),std=Array.from({length:n},(_,i)=>3**i);
  function bases(unit){let out=[];
    function visit(i,p,s){if(p.length===n){out.push(p);return;}
      for(let j=i;j<unit.length;j++){let a=unit[j];if(s.includes(a))continue;
        visit(j+1,[...p,a],s.concat(s.map(v=>add[v][a]),s.map(v=>add[v][neg[a]])));}
    }visit(0,[],[0]);return out}
  function subset(vs){let s=[0];for(let v of vs)s=s.concat(s.map(a=>add[a][v]));return [...new Set(s)]}
  return {N,ds,add,neg,can,lines,std,bases,subset};
}
{
  let {N,lines,std,bases,subset}=chart(3),bs=bases(lines),count=0;
  for(let i=0;i<bs.length;i++)for(let j=i;j<bs.length;j++){
    if(subset([...std,...bs[i],...bs[j]]).length!==N)throw Error('d3');count++}
  if(bs.length!==234||count!==27495)throw Error('d3 count');
}
{
  let n=4,{N,ds,add,neg,can,lines,std,bases,subset}=chart(n);
  let unit=lines.filter(a=>!std.includes(a)),bs=bases(unit),perm=[];
  function pp(a,r){if(!r.length){perm.push(a);return}for(let i=0;i<r.length;i++)pp([...a,r[i]],r.filter((x,j)=>i!==j))}
  pp([],Array.from({length:n},(_,i)=>i));
  let maps=perm.flatMap(p=>Array.from({length:8},(_,s)=>Array.from({length:N},(_,a)=>can(p.reduce((v,j,i)=>v+((s>>i&1)?(3-ds[a][j])%3:ds[a][j])*3**i,0)))));
  let key=a=>a.slice().sort((x,y)=>x-y).join(","),unused=new Set(bs.map(key)),reps=[];
  for(let b of bs){if(!unused.has(key(b)))continue;reps.push(b);for(let mp of maps)unused.delete(key(b.map(x=>mp[x])))}
  if(bs.length!==40717||reps.length!==285||unused.size)throw Error('d4 orbit count');
  let tested=0,possible=0,dist={};
  for(let b of reps){
    let s=subset([...std,...b]),C=new Set(Array.from({length:N},(_,i)=>i).filter(i=>!s.includes(i)));
    dist[s.length]=(dist[s.length]||0)+1;if(C.size<16)continue;possible++;
    let available=unit.filter(a=>!b.includes(a));
    for(let x of C){
      function grow(i,verts,span,vs){tested++;if(vs.length===4)throw Error('third basis witness');
        for(let j=i;j<available.length;j++){let v=available[j];if(span.includes(v))continue;
          let more=verts.map(a=>add[a][v]);if(more.some(a=>!C.has(a)))continue;
          grow(j+1,verts.concat(more),span.concat(span.map(a=>add[a][v]),span.map(a=>add[a][neg[v]])),vs.concat(v));
        }
      }grow(0,[x],[0],[]);
    }
  }
  if(tested!==97||possible!==1)throw Error('cube count');
  console.log(dist);
}
```

## 5. Archive splices and next obstruction

* [Affine signed cube graphic rigidity](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/affine-signed-cube-graphic-cut-space-rigidity.md) showed that bounded integer affine Boolean lifts have graphic cut support. Here equality in an F_3 affine-flat intersection forces graphic signed equations for a different reason: otherwise a coordinate attains all three residues. The pseudoforest is not an analogy but the exact equality carrier.
* [Signed interval forest Smith matching](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/signed-interval-forest-smith-matching.md) relates a tie chart to rank and torsion; here row independence allows a single *unbalanced* cycle, and its F_3 solution at 2 is excluded by Boolean data. This is a different rank setting, not a deduction about actual prime gaps.
* [Adaptive additive pools](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/adaptive-additive-pools-local-collision-kernels.md) retains branch-local collision kernels rather than global label counts. Here a missed target is exactly a full affine cube inside the union of defect cylinders; exhausting the 17-cell complement rather than scanning all third bases reduces the exact dimension-four verification.

Peer's [mixed-exponent reserve](https://github.com/eliottcassidy2000/math/commit/71e40ff17c949e2c12d3507014808158f50f1811) uses full-product saturation to design labelled tournament score/flip banks. Current theorem improves a different case: when first two ternary sheets have at most four independent double-line defects, a third arbitrary basis repairs them with no extra factors. It may connect to marked Gilbreath/coarse field signatures, but only if actual named directions have the specified defect geometry. Distinguish origin-proof coverage modulo 3 from integer absolute-difference control.

Next: arbitrary five-flats covers with independent normal spaces; classify near-maximal (not equality) cube intersections and test whether overlap plus their deficits still leave an uncovered point. The full p=3 dimension-independent question and other moduli remain open.
