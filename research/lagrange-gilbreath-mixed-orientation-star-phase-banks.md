# Mixed orientation two-star phase banks: exact cost and all minimizers

**PROVED (finite residue-board model).** Extends the [single residue tree phase-bank law](https://github.com/eliottcassidy2000/math/blob/716804e28160e13951bbe86b7e63dad6c625429f/research/euclid-gilbreath-prime-shore-residue-tree-phase-bank.md). Keep two named copies of a star with centers 0 and leaves indexed by the *same* bit positions. Outside the stars every residue is occupied by fixed loops. Let A be the set of a concordant bits, B the set of b reversed bits, a+b=n. On tape X the unoccupied leaf set on shore one is X; on shore two it is Y=X symmetric difference B. Include the center on a shore exactly when its leaf set is empty. A fixed bank of ordered phase pairs must intersect the resulting Cartesian product for every X. Negating both phase residues merely relabels these holes.

The sharp cost is a+1 for b=0, a+2 for b=1, and a+b+2 for b>=2. Moreover, all minimal banks are rigid: the a concordant leaves must use their corresponding diagonal pairs. If b=0 include (0,0); if b=1 include the two center-leaf pairs; if b>=2 include one directed Hamilton cycle on B and independently choose one (0,j) and one (i,0) with i,j in B. The exact number of optimal labelled banks is therefore 1 for b<=1, and b^2 (b-1)! otherwise.

## Proof

Restrict first to X contained in B. For a nonempty proper S=X subset B the hole product is S x (B minus S). Hitting every directed cut forces a strongly connected digraph on B. If b>=2 it has at least b arcs, with equality exactly a directed Hamilton cycle (all indegrees and outdegrees one, connectivity forces a single cycle). The two extreme tapes force a center-to-leaf and a leaf-to-center pair, disjoint from the cut pairs. For b=1 only the two extreme tapes occur. For b=0 empty X forces (0,0). This gives the stated minimum on the subboard of B plus center.

For each i in A take X={i}. With b>0, the first shore has only i and the second has i plus B; for b=0 both shores have only i. Thus every i needs a pair in its row, outside the subboard. This gives a further a pairs. At equality also take X=B union {i}; now the second shore has only i. So every i needs a pair in its column. With exactly a extra pairs, all are in A x A and form a permutation. The singleton test forces every such pair to be diagonal. Conversely these diagonals hit every tape with at least one concordant bit in X, and the subboard handles all other tapes. No assumptions about primality are needed.

## Hostile check and replay
An alleged marginal-product law gives (n+1)^2 rather than these linear costs. For n=4 the exact costs across b=0..4 are 5,5,6,6,6, and optimal-bank counts 1,1,4,18,96. Exhaustive subset enumeration agrees for every n=1..4 and every b; the following JS replay searches all useful increasing subsets and counts minimal ones.

```js
for(let n=1;n<=4;n++)for(let b=0;b<=n;b++){
 let a=n-b,all=(1<<(1<<n))-1,masks=[];
 for(let i=0;i<=n;i++)for(let j=0;j<=n;j++){
  let mask=0;for(let x=0;x<1<<n;x++){
   let y=x^(((1<<b)-1)<<a);
   if((i?x&(1<<(i-1)):x===0)&&(j?y&(1<<(j-1)):y===0))mask|=1<<x;
  }masks.push(mask);
 }
 let best=Infinity,count=0;
 function walk(i,k,mask){
  if(k>best)return;
  if(mask===all){if(k<best){best=k;count=0;}count++;return;}
  for(let j=i;j<masks.length;j++)if((mask|masks[j])!==mask)walk(j+1,k+1,mask|masks[j]);
 }
 walk(0,0,0);
 let expect=a+(b===0?1:b===1?2:b+2);
 let c=b<2?1:b*b*Array.from({length:b-1},(_,i)=>i+1).reduce((x,y)=>x*y,1);
 if(best!==expect||count!==c)throw Error([n,b,best,count]);
}
```

## Archive lenses
- [Antipodal arc cube, June](https://github.com/eliottcassidy2000/math/blob/dba52210f48b7f0c4d85c6029a4b635ee8533ef5/07-reflections/complement-is-the-antipodal-map-of-the-arc-hypercube.md): the exact bit-flip action suggests using partial complement on named coordinates rather than the quotient discarding their identity. Here the involution is X→X xor B, and only the named reversed bits generate directed cuts.
- [Signed-cycle transposition audit, September](https://github.com/eliottcassidy2000/math/blob/dba52210f48b7f0c4d85c6029a4b635ee8533ef5/05-knowledge/results/overnight2_20260906_signed_cycle_audit.md): the archive distinguishes odd and even zero classes; here the analogous useful move is to isolate the exact equality class rather than count witnesses only. The Hamilton cycle rigidity follows from degree-one constraints, not from the signed-cycle theorem.
- [No-three-in-line labelled diagonal density, September](https://github.com/eliottcassidy2000/math/blob/dba52210f48b7f0c4d85c6029a4b635ee8533ef5/05-knowledge/results/overnight8_20260906_no3line_diagonal_density.md): preserve coloured matching overlaps before averaging. Here row and column singleton tests force the entire extra matching to be the diagonal, not any permutation of concordant labels.

The phase result preserves eligibility of a simultaneous CRT pair on an abstract switch tape; it loses magnitudes, consecutiveness, and integer differences. To transfer to prime adjacency would require actual realizability or a different certificate eliminating impossible tapes. This is not a bound on actual prime gaps or on the Gilbreath wall. Next: replace each star by a rooted forest and determine when the reversed-cut subboard still forces a directed cycle.
