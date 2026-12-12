# Which symmetry survives? Golay's 55|34, the Mathieu orbit, and a prime four-card

2026-12-12. The [binary Golay centroid chart](heraclitus_golay23_centroid_89_and_collatz_ghost_primes_20261212.md) puts 89 nonzero syndromes at each of 23 centers. We obtain a native 55|34 split, an exact Mathieu orbit for the *whole chart*, and a different torsion test on the prime quartet. The Fibonacci equality, the modular-only period-five alias at 31, and the open [Erdős #592](https://www.erdosproblems.com/592) are not consequences of these finite identities.

## 1. Binary Golay: a native split, but not a Fibonacci identification

On each centroid fiber put the **transitive triple errors** on one side, and put the directed-triangle triples, pairs and singleton on the other. The split is
```
  55 = 5 × 11                 transitive triple orbits
  34 = 2 × 11 + 11 + 1         cyclic triple orbits, pair orbit, singleton
```
Indeed translation reduces to center zero. The square multipliers form a cyclic group of order 11 and act freely on non-singleton supports of size two or three, since an order-11 element can fix only 0 or an entire orbit of length 11. The seven triple-orbit representatives in the replay are (0,1,22), (1,2,20), (1,3,19), (1,4,18), (1,5,17), (1,7,15), (5,7,11). Only the second and sixth are cyclic. This names a natural split among Golay errors; it does not identify it with the 55- and 34-slot wings of a Fibonacci recursion. In particular the centroid multiplier clock has order 11.

### The simple group acts across charts, not inside one

The [binary Golay permutation group is M23, of order 10,200,960](https://www.sciencedirect.com/science/article/pii/S0924650908705452). It acts on syndromes and preserves unique decoding to errors of weight at most three. The stabilizer of the uncolored partition into centroid fibers is exactly the square affine group 23:11. To see this, the singleton at coordinate a identifies its fiber label a. If a coordinate permutation g preserves the fiber partition, the pair errors force
`g((a+b)/2)=(g(a)+g(b))/2` for every a≠b.
Subtract g(0); the pair with 0 gives preservation of halving, hence the general pair yields additivity when a≠b, with doubling covering equality. So g is affine. Translations and square multipliers preserve the partition and belong to the code group: on syndromes transport by ζ and by Frobenius, and 2 generates the eleven square multipliers. A nonsquare multiplier is odd on 23 points (a primitive multiplier is a 22-cycle on the nonzero points and a nonsquare is an odd power of it); translations are even. The simple group M23 is even, since its sign character is trivial. This excludes all other affine maps.

The Paley(23) tournament has that same stabilizer. The replay verifies this without a structural theorem: its 253 affine square maps act regularly on ordered arcs, and the pointwise stabilizer of the arc 0→1 has just one element by exact constrained enumeration. Thus the M23 orbit of centroid partitions and that of Paley charts are isomorphic transitive M23-sets, both of size
`10,200,960/253 = 40,320 = 8!`.
Mapping a translated chart to the identically translated tournament is well-defined. There is no assertion that M23 preserves a single chart's arcs. In fact an involution of a finite vertex set exchanges at least one pair, so it cannot preserve a tournament's orientation. Acting across charts is what avoids that obstruction.

## 2. The four primes carry the 9/8 torsion chart

Take the older [101–109 finite-field audit](../../04-computation/experiments/logic4_20261012/audit_B_gq_census_101_199.out)'s first four prime labels a,b,c,d=(101,103,107,109). This quartet has cross-ratio
`((c−a)(d−b))/((c−b)(d−a)) = 9/8`.
This is exactly the rational negative-sheet return slope in the [separate Collatz calculation](https://github.com/eliottcassidy2000/math/commit/909cb55b1cc200635ffe50e7b08ee0789f3e43cd), not an identification of the dynamics. The branch transformation is explicit: put t=(x−101)/2, u=3(t−1)/(2t), and D=3−2u. Then
`∏(x−r)=576 u(u−1)(8u−9)/D⁴`
over the four prime roots. Thus the quartic double cover is isomorphic on its smooth projective model to v²=u(u−1)(8u−9), with v=yD²/24, not just a curve with the same j. It has full rational 2-torsion and j=4·73³/81.

Here is the computed comparison at the three period-five primes. The signs are in ab,ac,ad,bc,bd,cd order; a plus means the forward Paley arrow. The elliptic trace is p+1−#E(Fp).

| p | Signs | Cyclic triangles in the four-card | #E(Fp) | Trace |
|---|---|---:|---:|---:|
| 11 | − − − + − − | 0 | 16 | −4 |
| 23 | + + + + + + | 0 | 16 | 8 |
| 31 | + − + + − + | 2 | 40 | −8 |

The matching point count at 11 and 23 does not give matching Frobenius trace; the 31 modular-only alias supplies a genuinely different four-card. At p=103 the quartet has precisely the 31 sign pattern; at 107 precisely the 11 pattern. At p=101 and 109 the quadratic signs are symmetric and are Paley graph signs, not arrows. Full replay below validates each characteristic.

## 3. Which seam loses the −11 mod 100 clock?

The three 2+2 partitions of four branch marks are the three seams of the four-holed sphere that separate it into two pairs of pants, at the level of the labeled partition (not claiming a unique isotopy class per partition). In the elliptic double cover those three labels correspond to the three nonzero 2-torsion classes: the two differences of ramification points from complementary pairs represent the same nonzero class. S4 acts on these three labels with kernel the Klein four group of double transpositions. The cyclic permutation of three selected seam labels is the C3 action compatible with an oriented triangle; the full S4 action is not.

Now 89≡−11 mod 100 has order ten: (−11)^k≡(−1)^k(1+10k) mod 100. On the quartet's residues {1,3,7,9} mod 10 it acts by negation, exchanging 1↔9 and 3↔7. On the actual primes that permutation is realized by the reflection x↦210−x. It is a double transposition, so **all three pants seam labels forget it**. In contrast reflection is an anti-automorphism of each Paley tournament at 11, 23, 31: −1 is nonsquare. Thus the orientation detects what the three torsion labels forget. The order-ten arithmetic clock and the order-eleven centroid stabilizer have no nontrivial common cyclic quotient.

## 4. Tetrahedral tree, Moore walk, and the #592 constraint

The [operation tetrahedron](hardy_operation_tetrahedron_minimal_pascal_carry_20261211.md) and [three-way cut completion](lagrange_recursive_tournament_operation_triangle_and_four_channel_cut_20261211.md) suggest a rooted carrier with a parent and a cyclically ordered triple of children. Put an oriented C3 on the children and take the parent as a marked fourth port. Iterating the child tournament lexicographically gives T_0 a point and T_(h+1)=C3[T_h,T_h,T_h]. The three top blocks are the maximal proper modules: a module meeting two blocks must contain the entire third (each vertex there distinguishes the two), then it must contain all remaining vertices for the same reason. Therefore Aut(T_(h+1))=Aut(T_h)^3⋊C3, with order 3^((3^(h+1)−1)/2). This gives an exact recursive odd-order symmetry, quite different from the sporadic group moving entire charts.

The underlying nonroot branching tree has degree four (parent and three children). The separate degree-two carrier is a walk around an odd cycle C_(2D+1), where the Moore count 1+2D is attained at diameter D; the two-sided infinite path is the local limit, not a finite-diameter Moore graph. Degree three is not ruled out: Petersen realizes degree 3 and diameter 2. The Fermat 5 and Petersen symmetry can therefore label local pieces without changing their graph degree.

For #592, one concrete restriction of this dictionary: complete joins cannot carry arbitrary cyclic substitutions in a K4-free witness. In a lexicographic substitution on any base triangle, a child block over a triangle vertex must be edgeless, since an internal edge plus one vertex from each of the other two blocks creates K4. For a triangle-free target even one base edge prevents internal edges at its ends. A route through the explicit Schipperus K4-free relation therefore needs sparse or marked joins rather than interpreting the three cuffs as complete joins. This is a local obstruction, not a proof of the ordinal relation.

## Replay

```js
const P=[101,103,107,109];
const fields=[11,23,31,101,103,107,109];
const mod=(x,p)=>(x%p+p)%p;
const qset=p=>new Set(Array.from({length:(p-1)/2},(_,i)=>mod((i+1)**2,p)));
function report(p){
 const Q=qset(p),L=x=>!mod(x,p)?0:Q.has(mod(x,p))?1:-1;
 const signs=P.flatMap((x,i)=>P.slice(i+1).map(y=>L(y-x)));
 const tri=(()=>{if(p%4!==3)return null;const e=(i,j)=>L(P[j]-P[i])===1;let n=0;
 for(let i=0;i<4;i++)for(let j=i+1;j<4;j++)for(let k=j+1;k<4;k++)if((e(i,j)&&e(j,k)&&e(k,i))||(e(i,k)&&e(k,j)&&e(j,i)))n++;
 return n;})();
 let leg=1,quart=2;
 for(let x=0;x<p;x++){leg+=1+L(mod(mod(x*(x-1),p)*(8*x-9),p));quart+=1+L(P.reduce((v,r)=>mod(v*(x-r),p),1))}
 return [p,signs.join(','),tri,leg,quart,p+1-leg,p+1-quart];
}
for(const p of fields)console.log(report(p));
for(const p of [11,23,31]){
 const Q=qset(p),rows=Array.from({length:p},(_,i)=>i);let n=0;
 for(let a=1;a<p;a++)for(let b=a+1;b<p;b++)if(mod(a+b,p)===0)n++;
 console.log({p,pairs:n});
}
const p=23,Q=qset(p),C=[0,0,0,0],all=[];
for(let a=0;a<p;a++)for(let b=a+1;b<p;b++)for(let c=b+1;c<p;c++)if((a+b+c)%p===0)all.push([a,b,c]);
const key=A=>A.join(','),seen=new Set(),orbits=[];
for(const A of all)if(!seen.has(key(A))){
 const O=[...Q].map(q=>A.map(a=>a*q%p).sort((a,b)=>a-b));O.forEach(B=>seen.add(key(B)));
 const [a,b,c]=A,cyc=Q.has(b-a)&&Q.has(c-b)&&Q.has(a+p-c)||Q.has(c-a)&&Q.has(b+p-c)&&Q.has(a+p-b);
 orbits.push([A,O.length,cyc]);}
console.log(orbits);function paleyFix(p){
 const Q=qset(p),E=(a,b)=>Q.has(mod(b-a,p));
 const m=Array(p).fill(-1);m[0]=0;m[1]=1;const used=new Set([0,1]);let nodes=0;
 function go(){
  nodes++;let x=-1,list=[];
  for(let a=0;a<p;a++)if(m[a]<0){
    const C=[];for(let b=0;b<p;b++)if(!used.has(b)&&m.every((c,i)=>c<0||E(i,a)===E(c,b)))C.push(b);
    if(!C.length)return 0;if(x<0||C.length<list.length){x=a;list=C;}
  }
  if(x<0)return 1;let n=0;for(const b of list){m[x]=b;used.add(b);n+=go();used.delete(b);m[x]=-1;}return n;
 }
 return [go(),nodes];
}
for(const p of [11,23])console.log([p,paleyFix(p)]);
```
