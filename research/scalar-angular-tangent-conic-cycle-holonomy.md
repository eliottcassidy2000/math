# The first conic gluing obstruction is a triangle of directed tangent pairings

[Riemann's conic witness](https://github.com/eliottcassidy2000/math/blob/5d166dd83b23ddd696d09ea0fdd43f28cde41ded/research/scalar-angular-cross-fiber-carry-decoupling-and-conic-witness.md) shows that a complete conic makes depth-two, first-relaxed tangent moments agree across the parent fibers. Here is the converse gluing test for a *prescribed* family of tangent flags and a counterexample to checking their pairwise extendability.

Work over F_p, p odd, in a marked projective plane. A flag consists of a nonzero point representative P_i and named tangent covector ℓ_i with ℓ_i(P_i)=0. Assume transverse pairs, meaning ℓ_i(P_j) is nonzero whenever i≠j. Assume the point set contains three noncollinear points. The following are equivalent.

1. One nonsingular conic extends all the flags.
2. There exist nonzero scalars c_i such that c_i ℓ_i(P_j)=c_j ℓ_j(P_i) for all pairs.
3. The product of ℓ_i(P_j)/ℓ_j(P_i) around every triangle is one. It suffices to test triangles through a single marked root.

When it exists, the conic is unique. Every pair always extends to some nonsingular conic, even when a triangular product obstructs a common extension.

## Read the ratio on the scalar comparison

Use reciprocal degree one, depth two, and changes of zero total in each parent fiber. A chosen nonzero first moment M_i in the named tangent line, modulo P_i, defines a covector det(P_i,·,M_i)=c_i ℓ_i, c_i≠0. Evaluate a secant normal L=det(P_i,P_j,·) on the two moments. Its readings are c_iℓ_i(P_j) and −c_jℓ_j(P_i). In particular for an arc of parent directions (no three collinear) the scalar first-relaxed test on a secant forces exactly condition 2. All other reads either miss the arc or read only one parent; once the conic exists, tangent reads vanish and secants cancel, exactly as in the conic witness. Taking a difference of two child amplitudes realizes each chosen tangent moment with zero total.

## Integrate the pair equations

A nonsingular conic is a symmetric matrix S up to overall scaling, and S P_i=c_i ℓ_i (covectors represented as columns), which proves 1⇒2. For 2⇒1, choose three independent P_i and define S by those equations on the three basis vectors. Pair agreement makes the matrix symmetric. In that basis its diagonal vanishes and each off-diagonal entry is nonzero, so the determinant is twice their product, nonzero at odd p. For an additional flag, the two covectors S P_i and c_i ℓ_i agree on each basis vector, by pair agreement and symmetry; hence the same equation holds. Its value on P_i remains zero. Since relative c_i are uniquely fixed by the pair ratios, the form is unique up to scaling. Finally the ratios are symmetric reciprocals when reversing an edge. A root specifies all the relative c_i, and triangles through it are exactly the consistency tests for every other edge. This is a complete directed-comparison test, not a claim that a tournament's unweighted orientation gives the ratios.

A pair always extends: the two points and the intersection of their tangent lines are independent by transversality. In this basis the conic XY−Z²=0 extends that pair. Thus pairwise extendability alone loses the triangular obstruction.

## Sharp ambiguity on three parents

Take the three coordinate points and tangent covectors (0,1,a), (b,0,1), (1,c,0), with a,b,c independently nonzero. The triangle product in cyclic order is 1/(abc). Every value in F_p^× occurs (p−1)² times among these normalized marked triples, and exactly the product-one triples glue. Over F₃ choose a=b=1 and c=−1: all pairs have a nonsingular completion, but no completion or nonzero zero-total tangent carry exists for all three chosen flags at once. These are fixed *tangent directions*, not a cross-parent erasure below the unrestricted support minimum in Riemann's theorem.

### Replay
```js
let checks=0;
const mod=(x,p)=>(x%p+p)%p;
for(const p of [3,5,7,11,13,17]){
 const cnt=Array(p).fill(0);
 for(let a=1;a<p;a++)for(let b=1;b<p;b++)for(let c=1;c<p;c++){
  // ell1=(0,1,a), ell2=(b,0,1), ell3=(1,c,0)--three arbitrary transverse tangents.
  const den=mod(a*b*c,p);let H=1;while(H*den%p!==1)H++;
  cnt[H]++;let found=0;
  // Scale the symmetric matrix to make its 12 entry one.
  for(let x=1;x<p;x++)for(let y=1;y<p;y++)
   if(x===a && mod(y*b-1,p)===0 && mod(y-x*c,p)===0)found++;
  if(found!==+(H===1))throw Error([p,a,b,c,H,found]);
  // For every nonincident prescribed pair, a nondegenerate completion exists:
  // in the basis consisting of its two points and tangent meeting, use XY-Z^2.
  checks++;
 }
 if(cnt.slice(1).some(x=>x!==(p-1)**2))throw Error([p,cnt]);
}
console.log(checks+" marked tangent triples, each nonzero holonomy equally frequent");
```

This recovers a finite cross-parent compatibility condition from scalar comparisons; it neither identifies the released Lean observable nor constructs a projective comparison space.
