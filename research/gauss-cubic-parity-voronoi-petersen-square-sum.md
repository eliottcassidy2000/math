# The cubic parity table, its exact 27-seam, and two marked graph readings

## Lattices first: what each cubic actually preserves

Read i³=a+bi+ci² in the ordered coefficient basis (1,i,i²). Multiplication by i has companion map
```
C(x,y,z)=(az, x+bz, y+cz).
```
Use the [cubic tournament/score-shell archive](https://github.com/eliottcassidy2000/math/commit/17f79bf9aeaef2be2aee27de08e87edaadb23a7c) and its [separate permutohedron view](https://github.com/eliottcassidy2000/math/commit/f22284c4100fe9f9a23169122e588acf11ce5143). In the usual integral coordinate scaling the cubic lattice is Z³, FCC is x+y+z even, and scaled BCC is x≡y≡z mod 2. Their respective Voronoi cells are cube, rhombic dodecahedron and truncated octahedron; see [Cesaroni–Novaga](https://cvgmt.sns.it/media/doc/paper/6677/latticepacking.pdf#page=4).

FCC maps into itself iff a+b+c is odd: the output sum differs from the input sum by (a+b+c−1)z. BCC maps into itself iff a≡1+b≡1+c mod 2: test the residue (1,1,1). Consequently the exact table is
```
FCC: 100, 111, 010, 001.
BCC: 100, 011.
Both: 100.
```
Every integer C maps the cubic lattice into itself. These are inclusions, not automatically Euclidean symmetries of the solids. In the listed even-a cases det C=a is even and equality of the integral lattice is impossible. When a=±1 the listed inclusions are equalities, since covolume is preserved. In this companion family the orthogonal maps require a=±1 and b=c=0. The representative (1,0,0) is the coordinate 3-cycle and truly preserves all three solids.

## Solve the common lift at every modulus

Define H_N={x+y+z=0 mod N} and D_N={x=y=z mod N} in (Z/N)^3. Test C on both to obtain the three defect reports
```
P=a+b+c−1,    Q=a−b−1,    R=a−c−1.
```
The map from (a−1,b,c) to (P,Q,R) has Smith factors (1,1,3). Joint zero is equivalent to b=c=λ, a=1+λ, 3λ=0 mod N. Therefore every modulus coprime to 3 has a unique solution, and mod 3^h there are exactly three. They reduce to the same branch at depth h−1; only the natural cyclic permutation can be lifted through *all* depths. This is an exact completion problem, not a failure of the mod-2 statement.

For h≥2, write T=C(1,0,0), d=(1,1,1)^t, C=T+λ d e₃^t and λ∈{0,3^(h−1),2·3^(h−1)}. Since λ²=0 mod 3^h, expansion of three steps gives C³=I+λ J, where J is the all-ones matrix. Hence the natural branch has order 3 and each nonzero alias has order 9. At 27 the three coefficient triples are (1,0,0), (10,9,9), (19,18,18). The aliases vanish as simultaneous-preservation branches when lifting to 81: any common branch there reduces to λ=0 mod 27. Keeping a third digit at this one scale is distinct from an exact lift.

The planar geometry is literal: x+y+z=0 cuts Z³ in the triangular A₂ lattice, whose Voronoi tiling is hexagonal and whose Delaunay tiling is triangular. A coordinate-plane cut of Z³ is square. None of those two-dimensional lattice cuts by itself tests 3-adic compatibility of H and D.

## The same four-state report can come from two different cubic lifts

Modulo 2, H and the diagonal D are complementary, so the four states in the quotient by D have the canonical representative in H. Both C(1,0,0) and C(0,1,1) preserve D and induce **the same** quotient map: their difference is the vector (z,z,z). The action is 3+1: fix zero and cycle the three nonzero states. But one lift fixes the nonzero diagonal point and is invertible; the other kills it. In fact the quotient is the exact automorphism action of a directed triangle with one dominating marked vertex. This keeps the full four-point orbit data rather than identifying parity with an unrooted Hamiltonian count. Compare the [odd/even center-deletion atlas](https://github.com/eliottcassidy2000/math/commit/dd62b7020ac5e3464f90644fe6db778043903854), where different marks are retained.

Add a fifth symbol fixed by this 3-cycle. The Petersen graph is the disjointness graph of its ten two-subsets. In the action it has one fixed vertex (the pair of the two fixed symbols) and three three-cycles of vertices. The two triples containing exactly one fixed symbol carry a C6: a pair on one side is disjoint from every opposite pair except its same-label partner. The remaining triple attaches each of those opposite partners to each other by a length-two path and also attaches to the fixed hub. This supplies the 5-cycle by combining a length-three C6 arm and a length-two attachment. On the same five labels, cyclic relabeling instead splits the graph into an outer and inner C5, with the matching between them. Thus there is an actual finite change from a marked ternary cycle to pentagonal geometry in Petersen, not an argument fixing the number of Fermat primes or a map from the whole Berggren tree.

## Read the four parity rails in the square-sum paths

If x and y have opposite parity and x+y is square, then x+y≡1 mod 8. Thus mixed edges come in four named residue rails, indexed by the even endpoint residue 0,2,4,6 mod 8. The [15-vertex Ferrers/Fano atlas](https://github.com/eliottcassidy2000/math/commit/c6d70ea0f8362bcdf171097a3c1e37ad5dfc08a5) supplies a different, seven-cycle mark. This four-rail read gives an exact small-order extension:
```
n=15   (1,2,2,2), one path up to reversal
n=16   (2,2,2,2), one path up to reversal
n=17   (3,2,2,2), one path up to reversal
n=23   (3,3,3,3), twice; (3,4,3,3), once
```
The same rail 0 mod 8 changes twice when extending 15→16→17, by edges 9–16 and 8–17. At 23, the two paths with equal mixed rail counts have endpoints {2,18} and {18,22}. Their edge sets differ by exactly 14–22 versus 2–14, both on the even-even rail 2 mod 4. Thus even adding same-parity edge counts cannot distinguish them; their endpoint mark can. The third path has endpoints {9,18}. The finite counts were obtained by DFS along square-sum edges, discarding only the reversed duplicate, as in this replay:
```js
for(const n of [15,16,17,23]){
  const a=Array.from({length:n+1},(_,x)=>Array.from({length:n},(_,i)=>i+1)
    .filter(y=>y!==x&&Number.isInteger(Math.sqrt(x+y))));
  function f(path,mask){
    const x=path.at(-1);
    if(path.length===n){if(path[0]<x){
      const v=[0,0,0,0];
      for(let i=1;i<n;i++){
        const [s,t]=path.slice(i-1,i+1);
        if((s+t)%2) v[((s%2?t:s)%8)/2]++;
      }
      console.log(n,path[0],x,v,path);
    }return;}
    for(const y of a[x])if(!(mask&(1<<y)))f([...path,y],mask|(1<<y));
  }
  for(let x=1;x<=n;x++)f([x],1<<x);
}
```
The shared principle is that the parity quotient preserves a small chart but can erase a whole branch, an endpoint, or a depth-three carry. The examples do not assert a global square-sum Hamiltonian theorem or an arithmetic equivalence among the models.
