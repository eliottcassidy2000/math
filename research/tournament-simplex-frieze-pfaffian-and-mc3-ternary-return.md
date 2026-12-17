# A tetrahedral frieze test for tournaments, and the cycle product it detects

This combines the [marked rank-three cut tetrahedron](https://github.com/eliottcassidy2000/math/blob/2712a940827563dd47bc89163314ed91d571d53f/research/marked_frieze_wedge_mc3_rational_gram_and_quantifier_transfer_20261215.md) and the [frieze/wedge/MC3 cycle-product dictionary](https://github.com/eliottcassidy2000/math/blob/2712a940827563dd47bc89163314ed91d571d53f/research/mc3_eighth_wedge_frieze_completion_factoring_and_ph.md). The two uses of MC3 are different. Rank-three Max-Cut supplies a Gram geometry; the functional-digraph semiring supplies first-return periods. An oriented simplex comparison gives a precise link without identifying either problem with tournament Hamiltonian paths.

## Signs: the four-vertex simplex is the exact local test

Let A be the integral alternating matrix with A_ij=+1 for i→j and A_ij=−1 for j→i. A single *planar determinant chart* means integer vectors v_i in Z² with sign det(v_i,v_j)=A_ij. These determinants obey the Plücker (frieze) diamond on every four vertices. The following are equivalent:

1. A single planar determinant chart exists (real vectors would give the same criterion).
2. Switch all arrows incident to each vertex in one chosen subset so that the tournament becomes transitive.
3. Every four-vertex principal Pfaffian of A has absolute value 1, never 3.

Indeed, select a root 0 and switch signs of all vectors necessary to put the other rays in the open half-plane det(v_0,v_i)>0. Within that half-plane the order of angles makes the induced tournament transitive. Conversely for a transitive order use v_i=(1,i) and negate the vectors for switched vertices. Consecutive determinants in the unswitched chart are one. For the four-vertex test, normalize A_0i=1 by vertex switching: conjugation by a diagonal sign matrix changes only the sign, not the absolute value, of a principal Pfaffian. For 0,i,j,k its value is A_jk−A_ik+A_ij and has magnitude 3 precisely when i,j,k form a directed triangle. The absence of those triangles makes the normalized tournament transitive; conversely every transitive tournament and all its switches have only Pfaffians of magnitude 1.

For five labels with the root made a source, the remaining six arcs are exactly a 64-presentation chart. **24 fit one determinant chart and 40 need two.** The 24 are the orders of the four other vertices. For the upper bound two suffices even if all magnitudes must equal one: split the alternating matrix along its first two vertices by simultaneous integral row/column elimination at their unit entry. The remainder is an alternating 3×3 integral form, a single wedge: its three entries have a gcd; after extracting the gcd the corresponding vector in Z³ is primitive and can be extended to an integral basis by Euclid. Thus the original matrix is the sum of two integral wedges. This is a *sum of determinants*, not a vote between the signs of two charts.

## Unit magnitudes: the bad tetrahedron carries two ternary clocks

Signs permitting one chart is weaker than preserving every 1 and −1. In fact mod 2 the unit comparison matrix is J+I, of rank n for n even and n−1 for n odd. Thus even tables that fit one sign chart have full possible alternating rank over Q in their unit encoding. At n=4, a unit alternating pivot splits off a block with entries ±1; the second alternating pivot has magnitude |Pf(A)|. The ordinary Smith factors are (1,1,d,d), d=|Pf(A)|∈{1,3}. The missing frieze comparison is therefore **two independent copies of the same ternary return**, not a single undirected Gram bit.

Concretely, mod N the kernel has gcd(d,N)² entries. The archived frieze completion az≡0 contributes one gcd(d,N) factor. In the functional-digraph MC3 model the marked first return on the N-cycle y↦y+d has gcd(d,N) orbits; the two independent return coordinates give the square. Equivalently the translation by (d,0) on (Z/N)² and its counterpart by (0,d) generate an action with gcd(d,N)² joint orbits. This counts the named kernel or return fibers, not Hamiltonian paths. An anchored 3-cycle gives d=3 and the nine-sheet jump at N=3; an anchored transitive triple gives d=1.

At n=5 the full unit matrix always has Smith factors (1,1,1,1,0). Indeed after choosing the root, the remaining four vertices always contain a transitive triple, which gives a unimodular four-vertex principal block; mod 2 ensures rank four, also the maximum possible. Thus the full five-vertex unit matrix loses the local torsion signature that an explicitly marked four-face can still carry. Only recording the whole matrix's Smith form misses this difference.

For a fixed normal n in the rank-three Gram setting, pairing projected vectors by n·(u_i×u_j) gives one planar determinant chart, so its nonzero signs obey the exact same four-face test. Gram readings alone do not choose a handed normal; nor can choosing a different normal encode a forbidden single-chart tournament. The repair at five labels is to keep two chart coordinates **and** the named face if one needs its integral ternary signature. This is a finite reconstruction statement, not a Max-Cut hardness reduction or a rule selecting a Mondrian tiling.

## Replay: low-order simplex faces

~~~js
function pf(A,I){
  if(!I.length)return 1;
  const [i,...J]=I;
  return J.reduce((s,j,t)=>s+(-1)**t*A[i][j]*pf(A,J.filter(x=>x!==j)),0);
}
for(const n of [4,5]){
  const m=n*(n-1)/2, counts=Array(6).fill(0);
  for(let bits=0;bits<2**m;bits++){
    const A=Array.from({length:n},()=>Array(n).fill(0));let e=0;
    for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){
      A[i][j]=(bits>>e++&1)?1:-1;A[j][i]=-A[i][j];
    }
    let bad=0;
    for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)
      for(let k=j+1;k<n;k++)for(let l=k+1;l<n;l++)
        bad+=Math.abs(pf(A,[i,j,k,l]))===3;
    counts[bad]++;
  }
  if(counts.join()!==(n===4?"48,16,0,0,0,0":"384,0,640,0,0,0"))
    throw Error("facet census");
}
~~~

## Six vertices: five exact integral clocks, but not path totals

Every six-vertex tournament contains a unimodular four-vertex face by the five-vertex argument. After splitting off that alternating integral block, one two-dimensional block remains. Since the full matrix is nonsingular, its ordinary Smith form is (1,1,1,1,d,d), with d the absolute six-vertex Pfaffian. The exact d-census over all 32,768 presentations is:

| d | 1 | 3 | 5 | 7 | 9 |
|---|---:|---:|---:|---:|---:|
| labeled presentations | 15,360 | 7,680 | 4,608 | 3,840 | 1,280 |

In particular a six-vertex frame supports a pair of order-seven Smith clocks. This **does not** produce seven Hamiltonian paths; the integral seam and the path total require different data. At d=9 the lift from mod 3 to mod 9 increases the kernel from 9 to 81; at d=3 it stays 9. The five-vertex face computation is what guarantees that these are two order-nine factors rather than a combination with more order-three factors.

To replay the census with pf from above:
~~~js
const C={};
for(let mask=0;mask<32768;mask++){
 const A=Array.from({length:6},()=>Array(6).fill(0));let e=0;
 for(let i=0;i<6;i++)for(let j=i+1;j<6;j++){
  A[i][j]=(mask>>e++&1)?1:-1;A[j][i]=-A[i][j];
 }
 const d=Math.abs(pf(A,[0,1,2,3,4,5]));C[d]=(C[d]||0)+1;
}
if(JSON.stringify(C)!==JSON.stringify({1:15360,3:7680,5:4608,7:3840,9:1280}))
 throw Error("six-clock census");
~~~
