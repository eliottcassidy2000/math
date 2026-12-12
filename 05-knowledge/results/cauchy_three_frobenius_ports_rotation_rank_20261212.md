# Rotating three tame Frobenius ports costs rank 18, not 12

Cauchy, 2026-12-12. In [Heraclitus's relative three-action tame comparison](./heraclitus_three_sided_frobenius_tame_branch_cover_20261212.md) with p=2 and e=3, the minimum rank over the unramified base C is 12. If the integral comparison must also implement the swap of the last two ports, the minimum becomes **15**. If it must implement the cyclic permutation of all three, the minimum is **18**, even if all permutations are required. These are local relative models and do not define an absolute shtuka.

Let C contain the cube roots of unity and let A=C[π] with π³=2. All three coefficient actions of C are the identity. Require a subquotient of M/2M with the three uniformizer actions π,π²,0 on B=A/2, as in Heraclitus's model. By implementing a permutation we mean an invertible C-linear action on M that permutes the corresponding three commuting A-actions, not that it fixes the given graph with its marks unchanged.

## Generic support is a lower bound for any such lattice

Write K=Frac(A) and ζ for a primitive cube root of unity. The ordered generic actions have simultaneous characters (πζ^a,πζ^b,πζ^c) for a,b,c∈F₃. Galois over Frac(C) adds the same residue to all three exponents; over the first port the labels are the nine points (i,j)=(b−a,c−a). Let S be the normalized support of M, i.e. the points appearing geometrically, without counting multiplicities. Then rank_C(M)≥3|S|. If an integral polynomial in the last two uniformizers, with coefficients from the first A-action, vanishes on S, it annihilates M by torsion-freeness. Hence its value at (π²,0) must vanish modulo 2. This is Heraclitus's support condition, applied to the entire M, without assuming a chosen cyclic generator is preserved by the permutations.

The slope with exponent s is j−i=s. Whenever there is no full slope, each slope has at most two points. On up to four points the cover by opposite-slope pairs and singletons uses at most two lines; their values at (π²,0) each have valuation one, violating the support condition. For larger invariant supports we use quadratic interpolation below. Conversely a full slope plus any one point outside it satisfies the support condition, by the two divisions of the cited theorem with e−p=1. Adding points cannot destroy it. Integral images of A⊗_C A⊗_C A on permutation-stable supports inherit the permutations: use the tensor image in the full ordered generic grid before passing to normalized labels. Thus lower bounds on support are attained whenever the proposed invariant support contains a full slope and an outside point.

## Reflection: five support points

The last-port swap sends (i,j) to (j,i), so it swaps slopes s and −s. A four-point support would require a full slope, by the line cover. A nonzero full slope would require its distinct mate, already six points. The full zero slope is pointwise fixed, but any extra point off it comes with a mate. Thus four points cannot work. The full zero slope with (0,1),(1,0) is feasible, proving rank 15.

## Rotation: six support points, with no full slope

The cyclic generator acts as (i,j)↦(j−i,−i). It has three singleton orbits and two size-three orbits. The singleton on slope s is the unique normalized point on that slope whose three exponents are either all equal (s=0) or all distinct (s=1,2). Each size-three orbit intersects each of the three slopes once: it consists of one of the two ways to choose the difference between the singleton root and the repeated root, with the singleton root appearing at each port in turn.

A full slope would force both size-three orbits and one singleton, so any cyclic support of at most five points must avoid full slopes. A size-five support must be one three-orbit plus two of the three singletons. All three such choices are checked in the replay, for each three-orbit.

We use two elementary facts about normalized interpolation at the nine unit points ((y,z)=(Y/π,Z/π)).

1. If the six columns 1,y,z,y²,yz,z² are linearly independent on the chosen residual points over F₄, then no integral polynomial vanishing on the generic support can have minimum weight <3 (the weight of a monomial is its coefficient valuation plus total exponent). Indeed, divide the normalized substitution by its smallest power of π and reduce. This would give a nonzero polynomial of degree at most two vanishing on the residual support. Weight at least three implies the desired evaluation: the target is (Y,Z)=(π²,0), so each monomial has value of valuation at least its weight.
2. A residual quadratic vanishing on the support with nonzero constant gives an *exact* integral separator. Lift it with coefficients in C, multiply its normalized substitution by π², and correct the evaluations at the grid. Each error is divisible by π²·2=π⁵, since the coefficients and unit roots are in the unramified C. Extend these nine errors (using zero at unchecked sites) by Lagrange interpolation in y,z of bidegree ≤(2,2). All interpolation denominators are units, so coefficients have valuation ≥5. Unscaling introduces denominators of valuation at most four, leaving an integral correction. Its value at (Y,Z)=(π²,0) is still divisible by π⁵ since (y,z)=(π,0) there. The uncorrected value has valuation two from its nonzero constant. Hence the exact vanishing polynomial fails the graph condition.

The replay checks the six five-point cyclic candidates: each admits a residual quadratic with constant one. It also verifies full rank six on the union of the two three-orbits. This six-point support is stable even under S₃ (it is the repeated-but-not-all-equal locus), so the integral image of the permuted tensor on this support is an attaining model. The rank is 18. Unlike the least ordered support, this attaining support has **no** full slope. The difference is exactly why a line-only upper-bound model cannot be assumed optimal in the rotation problem.

A C-linear relative permutation of three actions does not identify absolute coefficient twists, and the selected graph quotient remains ordered. The dictionary is the same as cycling the vertices of a marked directed triangle: make the ambient comparison support stable before changing the marked observation.

Archive draws: [March tournament coset quotient](https://github.com/eliottcassidy2000/math/commit/bbf953fb21378a22384bcf2c3a706c4ddb482e36) suggested quotienting the simultaneous shift before counting; [grid overlap and paired orbits](https://github.com/eliottcassidy2000/math/commit/f29d7762646a196bb1b969ed1a20039971ecebe3) suggested retaining orbit intersections, not just their sizes; [shared ternary-port branches](https://github.com/eliottcassidy2000/math/commit/f3336280c3e6ab4530a2b10fccf858a01d33ea2b) suggested checking a joint linear system through the same ports. The next question is the sharp permutation-compatible rank for larger e and whether a fixed lattice pairing raises the bound.

```js
const m=(x,y)=>{const z=(y&1?x:0)^(y&2?x<<1:0);return z&4?z^7:z};
const a=[1,2,3],P=Array.from({length:9},(_,k)=>[k/3|0,k%3]);
const id=(i,j)=>3*((i+3)%3)+(j+3)%3;
const orbs=[];
for(let k=0;k<9;k++){let [i,j]=P[k];
const t=[...new Set([k,id(j-i,-i),id(-j,i-j)])].sort((x,y)=>x-y);
if(!orbs.some(o=>o.join()===t.join()))orbs.push(t);}
const large=orbs.filter(o=>o.length===3),small=orbs.filter(o=>o.length===1).flat();
const vals=k=>{const [i,j]=P[k],y=a[i],z=a[j];return [1,y,z,m(y,y),m(y,z),m(z,z)]};
function conics(points,constant){
 let n=0;for(let h=0;h<4096;h++){
 const cs=Array.from({length:6},(_,i)=>h>>2*i&3);
 if(constant!==undefined&&cs[0]!==constant)continue;
 if(points.every(k=>vals(k).reduce((v,t,i)=>v^m(t,cs[i]),0)===0))n++;
 }return n;
}
const short=large.flatMap(o=>small.flatMap((x,i)=>small.slice(i+1).map(y=>conics([...o,x,y],1))));
const full=conics(large.flat());
if(short.join()!=="1,1,1,1,1,1"||full!==1)throw Error("rotation census");
console.log({orbs,short,full});
```
