# A signed tournament triangle reads the five symmetry channels of a cube cut

This extends the archived [three-to-five Platonic tournament ports](../05-knowledge/results/platonic_dual_five_mixed_pollock_ogg_20261209.md), the [27/125 Pollock cut](nemenyi-moore-27-125-ramified-split-pollock-addresses.md), the [cubic-solid generator dictionary](mondrian-zonotope-tournament-tree-tiles-one-four-sixteen.md), and [the FCC/BCC four-slot lattice](gauss-pollock-fcc-bcc-tetrahedral-window.md). That earlier Platonic chart has one bare triangle and four rooted ports. Here the five objects are symmetry types on the actual geometric marks, and the change of symmetry group really is an automorphism-tower step.

## The cut at the same body diagonal in three solids

Use the archive's common frames: the cube C has |x_i|≤1; the rhombic dodecahedron R has |x_i|+|x_j|≤2 for each pair; the regular truncated octahedron B has |x_i|≤2 and Σ|x_i|≤3. For a fixed oriented body diagonal (1,1,1), remove the cap x₁+x₂+x₃≥3−h, and the reflected cap at the other end. The central slab is setwise fixed under inversion. The positively oriented cap, for 0<h<1, has these exact differences:

| Solid | At supporting plane x₁+x₂+x₃=3 | Volume of one depth-h cap |
|---|---|---:|
| Cube | One vertex | h³/6 |
| Rhombic dodecahedron | One vertex | 4h³/6 |
| Truncated octahedron | A hexagonal face | 3h+O(h²) |

Set d_i=1−x_i. For C the cap is the simplex d_i≥0, Σd_i≤h. For R substitute a_i=d_j+d_k, where {i,j,k}={1,2,3}. The map has determinant 2, commutes with coordinate permutations, and the cap is exactly a_i≥0, Σa_i≤2h. The inverse gives |d_i|≤h, so all x_i are positive and no omitted absolute-value inequality cuts the simplex. Thus the two tetrahedral cuts really are linearly equivalent, but the lattice map has determinant 2, and the volume multiplier is 4, not 1. For B the support face has the six permutations of (2,1,0), a regular hexagon of side √2. Its area is 3√3, and the cut's normal thickness is h/√3. Cross-sectional area changes by O(h) near the face (vertices are piecewise affine in height), giving the stated leading term. The two reflected ends do not imply the same Pollock number in the three solids.

## The tournament stores the sign of an ordinary tower step

The rotation group of the cube is S₄ on its four body diagonals. The three ways to partition the four diagonals into two pairs carry an action of S₄ with kernel the Klein four group V₄; they are the three unsigned coordinate axes in the four-offset chart. Make them a directed triangle. The induced action preserves the triangle exactly for A₄ and reverses it exactly on the odd coset: a transposition on the four diagonals transposes two of the three matchings. This is a tournament **on matchings**, not a claim that A₄ is an automorphism group of a plain four-vertex tournament.

The actual tower is A₄ → Aut(A₄)=S₄ → Aut(S₄)=S₄. To verify the first equality, an automorphism acts on the four Sylow-3 subgroups of A₄. If it fixes them all, equivariance for conjugation forces every element and its image to induce the same permutation on the four subgroups. The conjugation action is faithful (these subgroups are the point stabilizers), so the automorphism is the identity. Conjugation by S₄ realizes all 24 permutations of the four subgroups. For the second equality, any automorphism of S₄ preserves transpositions, distinguishable from double transpositions by conjugacy class size. Of the triples of pairwise noncommuting transpositions, exactly the four stars generate S₄; the others are triangles generating S₃. The action on stars is faithful, since each transposition is the intersection of two stars. Inner automorphisms already realize the 24 actions. Thus this is a one-step example with no further unknown rungs, distinct from the archive's [larger ternary iteration](euler-ternary-tournament-first-complete-rung.md).

## Exact 3→5: one unsplit channel and two converse pairs

Work over ℂ. Let V be the sum-zero module on the four body diagonals; W the sum-zero module on the three matchings; ε the sign character, i.e. the preserve/reverse sign of the tournament. Below the step, take orbits of irreducibles of A₄ under conjugation by an odd permutation. The three rows are exactly these orbits. Above the step, the five irreducibles of S₄ fall as follows.

| A₄ orbit of modes | S₄ modes | Sign-twist behavior |
|---|---|---|
| Trivial | 1, ε | Exchanged |
| 3-dimensional zero-sum mode | V, V⊗ε | Exchanged |
| Two nontrivial C₃ characters | W | Fixed up to isomorphism |

Indeed A₄/V₄=C₃, and on restriction W is the pair of opposite triangle Fourier modes. Odd permutations exchange them, so W stays irreducible upstairs and W⊗ε≅W. On the four diagonals A₄ is doubly transitive, hence V restricts irreducibly. The two extensions of V differ on a transposition where V has trace 1. The squared dimensions 1+1+9+9+4=24 exhaust S₄. Thus the two paired sides genuinely split while one stays single, as in the archived Schläfli specialization; the geometric polar involution, cap inversion, and tensoring by ε are not being identified. In group terms the fixed channel was an **exchanged pair** below the step, not an individual fixed line.

## Where the fifth channel actually enters the cap ledger

The eight *oriented cap directions* are the cube corners. Their stabilizer in S₄ is C₃. On the four antipodal pairs, cap averages give 1⊕V. Cap differences give ε⊕(V⊗ε): choose positive corners by coordinate product +1. A proper signed coordinate permutation swaps that choice exactly when its induced permutation on the three coordinate axes is odd, which is the tournament converse sign above. Therefore **one averaged height per cap does not see W**, even if all eight means are known. The zero-sum matching-triangle register supplies exactly the missing mode.

Alternatively keep the individual sites in the tetrahedral caps of an n×n×n cube, with cap sites marked by their oriented direction even if other cuts share sites. In one cap the sites are nonnegative triples with sum ≤n−2; the C₃ stabilizer cyclically permutes the coordinates. Write t=T_(n−1) and f=1+floor((n−2)/3) for the number of sites and the number fixed by a nonidentity rotation (all three offsets equal). Then a=(t+2f)/3 is the trivial multiplicity and b=(t−f)/3 the multiplicity of each nontrivial character. Taking all eight marked caps induces this module to S₄. By restriction and character inner product on C₃, the multiplicities of (1,ε,V,V⊗ε,W) are **(a,a,t,t,2b)**: the two 3-dimensional modes each restrict to all three C₃ characters once, and W restricts to the two nontrivial ones. Consequently n=3 is the *first* cut that recovers the fifth channel from cap sites alone. At the archive's two cube sizes the multiplicities are (2,2,4,4,2) and (8,8,20,20,12), with total dimensions 8·4 and 8·20. The fixed mode is a directional contrast inside the reflected tetrahedra, not another volume term.

## Integer replay

~~~js
const perm=a=>a.length?a.flatMap((v,i)=>perm(a.filter((_,j)=>i!==j)).map(p=>[v,...p])):[[]];
const P=perm([0,1,2]), S=perm([0,1,2,3]);
const sign=p=>(p.reduce((s,x,i)=>s+p.slice(i+1).filter(y=>x>y).length,0)%2?-1:1);
const axes=['01|23','02|13','03|12'];
const act=(p,k)=>axes.indexOf(k.split('|').map(z=>[...z].map(i=>p[i]).sort().join('')).sort().join('|'));
const u=p=>p.filter((v,i)=>v===i).length-1;
const w=p=>axes.filter((k,i)=>act(p,k)===i).length-1;
const ch=[p=>1,sign,u,p=>sign(p)*u(p),w];
for (const [i,f] of ch.entries()) for(const [j,g] of ch.entries())
 if(S.reduce((n,p)=>n+f(p)*g(p),0)!==(i===j?24:0))throw Error('orthogonality');
for (const p of S) if(sign(axes.map(k=>act(p,k)))!==sign(p)||sign(p)*w(p)!==w(p)) throw Error('converse');
for(let n=2;n<=30;n++){
 const L=n-2, pts=[];
 for(let i=0;i<=L;i++)for(let j=0;j<=L-i;j++)for(let k=0;k<=L-i-j;k++)pts.push([i,j,k]);
 const H=S.filter(p=>p[3]===3&&sign(p)===1);
 const T=n*(n-1)*(n+1)/6,f=1+Math.floor(L/3),a=(T+2*f)/3,b=(T-f)/3;
 const actual=ch.map(g=>H.reduce((s,p)=>s+g(p)*pts.filter(v=>v.every((x,i)=>x===v[p[i]])).length,0)/3);
 if(pts.length!==T||actual.join()!==[a,a,T,T,2*b].join())throw Error('cap multiplicity '+n);
}
~~~

This matches the three-to-five pattern by an actual tower and marks the first non-averaged cap where all five modes are visible. It does not extend Pollock's global pure-summand bounds.
