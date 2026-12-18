# Luminet's dodecahedral gluing as a marked tournament family

[Luminet, Weeks, Riazuelo, Lehoucq and Uzan](https://arxiv.org/abs/astro-ph/0310253) use the Poincaré dodecahedral space: opposite pentagonal faces are paired by a 36-degree twist, and the spherical cover has 120 cells with binary icosahedral deck group G=2I. The following is about that mathematical model, not evidence that it describes the universe.

## The 120-cell comparison graph is missing exactly one matching

Identify the marked cell centers with unit quaternions in G, choosing the convention of left deck translations. For an imaginary direction u, orient a comparison by
```
g → h  iff  <u, Im(g⁻¹h)> > 0 .
```
Take u off the finitely many walls. Inverse unit quaternions negate their imaginary part. Thus all comparisons except g versus −g are oriented, exactly **7,080 of the 7,140** unordered pairs. Those remaining **60 antipodal pairs** cannot be oriented equivariantly: the central translation −1 exchanges their endpoints. This is not a flaw in the model; it is precisely the binary gluing bit a single invariant tournament would have erased.

On the 60 projective pairs, choose a representative of each. This does give an ordinary tournament. Changing a representative reverses all the incident arcs, since −1 is central and changes the imaginary sign. The deck action therefore preserves its **switching class**, not necessarily the chosen tournament. More faithfully, keep the binary multiplication defect: for a section s of G→A5, write s(x)s(y)=c(x,y)s(xy), c∈{±1}. Associativity gives the cocycle identity. At any nonidentity involution x in A5, **c(x,x)=−1** with s(1)=1, independently of the section, because both lifts have order four. No change of local representatives can erase that defect.

## The six face-pair signs form 12 pentagons and 20 triangles

The nearest nonidentity center displacements have quaternionic distance π/5: they lift the 72-degree rotations about the six fivefold axes. This distinguishes the face twist/short quaternionic angle from its doubled angle in the rotation group. The six independent inverse-pair face signs consequently change on six great circles perpendicular to the icosahedral vertex axes. Their arrangement has 30 intersection points, 60 edges, and 32 regions. The code below checks that no three circles meet.

The rotation group A5 acts on the chambers. One chamber contains a fivefold axis point, another a threefold axis point. Neither lies on a wall (check a vertex and the face center proportional to (1,1,1), then rotate). Their chamber stabilizers are exactly C5 and C3: average an interior ray over the stabilizer to get a nonzero common fixed axis, so the stabilizer is cyclic, and the icosahedral rotation orders are 2,3,5. The two chamber orbits have 12 and 20 members, exhausting the 32 regions. Each face count is a positive multiple of its stabilizer order: its odd cyclic rotation cannot fix a wall edge unless its rotation axis is normal to that wall, which is incompatible with the fixed ray lying inside the region. The total edge incidences are 120, forcing **12 pentagons and 20 triangles**, not merely a numerical match to the icosidodecahedron.

## An exact 120 → 240 → 480 orientation ladder

Every noncentral imaginary direction in G lies on one of the 15 twofold, six fivefold, or ten threefold axes. The distinct normals are, respectively, antipodal classes of icosahedral edge midpoints, vertices, and face centers. Start with just the twofold-axis walls (the H3 reflection arrangement). Then add the six nearest-face axes, then the ten remaining axes. Exact enumeration over Z[φ], φ²=φ+1, gives:
```
normals                        15              21                  31
intersection-line counts by k  2:15,3:10,5:6   2:30,3:10,4:15,5:6  2:60,3:40,5:6,6:15
direction chambers             120             240                 480
```
Here k counts the circles through each of the two antipodal points on a line. Euler's relation gives regions = 2+2·Σ(k−1). Every chamber has a distinct sign vector because each sign region is an intersection of open half-spaces. In particular **480** is the exact number of marked partial tournaments obtainable by a generic imaginary direction, not the number of ways of choosing the 59 inverse-pair bits arbitrarily. No rotation axis lies inside any of the 480 chambers (the replay checks that each axis is perpendicular to another). Hence the 480 chambers are eight free A5-orbits. Each original H3 chamber contains two intermediate, then four final chambers, since the arrangements are invariant under the full icosahedral reflection group. This is a literal new orientation ladder, not an identification with the archive's separate spherical-memory refinement maps.

## Completing the 60 antipodal comparisons and keeping handedness

Independently choose w∈S³ and orient g versus −g by the sign of <w,g>. The 60 walls for this decision are exactly the reflection hyperplanes of H4: [the binary icosahedral unit quaternions are its 120 roots](https://www.mdpi.com/2073-8994/10/8/326), hence there are **14,400** completion chambers. Left multiplication carries w to kw, as required if the frame is transported rather than frozen. Its action on these chambers is free: a fixed chamber would have a nonzero invariant ray obtained by averaging, while nonidentity left multiplication fixes no nonzero quaternion. For a fixed generic u there are exactly 120 deck-orbits of such completions. This is a count in the linear-direction model, not a claim that all abstract completions arise that way.

A mirror check is also explicit. The left rule uses g⁻¹h; the right rule uses hg⁻¹. Quaternion conjugation (inversion on unit quaternions) swaps left and right and reverses every arrow for the same u. With the same named cell frame they differ: choose a nearest displacement s, and choose g whose rotation sends its imaginary direction to its negative. Then on (g,gs) the left displacement is s and the right displacement is gsg⁻¹=s⁻¹. Such g exists because the icosahedral rotation group is transitive on the 12 directed vertex axes. Thus a signed comparison distinguishes the two conventions on a marked pair; an unmarked set of lengths cannot. On the sphere, orientation-reversing isometries swap left and right action rather than normalizing the same left deck group (the two deck groups intersect in {±1}). The tournament construction is not a claim about astronomical handedness.

## Archive transfers and exact replay

The [Petersen cuff double](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/shannon_petersen_dodecahedral_cuff_cover_a5_pants_20261212.md) marks an ordered duad to retain cuff orientation. The [five-label binary pencil](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/riemann_tournament_petersen_two_dodecahedral_lifts_20261212.md) produces dodecahedral lifts whose pair is canonical but whose individual sheet is not. The [recursive Petersen register](https://github.com/eliottcassidy2000/math/blob/main/research/golden-geodesic-recursive-petersen-register-minimum-lifts.md) distinguishes the projected register from its marked lift. Here the analogous distinction is the projective switching class versus the binary quaternion multiplication and its 60 missing orientation choices.

The following counts the arrangements by exact ring operations only. The icosahedron vertices are the cyclic permutations of (0,±1,±φ). Their length-two edges and triangular faces give the other two axis families.

```js
const z=[0,0],one=[1,0],p=[0,1],an=([a,b],[c,d])=>[a+c,b+d],neg=([a,b])=>[-a,-b],mn=([a,b],[c,d])=>[a*c+b*d,a*d+b*c+b*d],zero=([a,b])=>a===0&&b===0;
const add=(u,v)=>u.map((x,i)=>an(x,v[i])),dot=(u,v)=>u.reduce((a,x,i)=>an(a,mn(x,v[i])),z),cross=(u,v)=>u.map((_,i)=>an(mn(u[(i+1)%3],v[(i+2)%3]),neg(mn(u[(i+2)%3],v[(i+1)%3]))));
const parallel=(u,v)=>cross(u,v).every(zero),same=(a,b)=>zero(an(a,neg(b)));
const V=[];
for(let j=0;j<3;j++)for(const a of [one,neg(one)])for(const b of [p,neg(p)]){const r=[];r[j]=z;r[(j+1)%3]=a;r[(j+2)%3]=b;V.push(r);}
const sol=[],eds=[];const edge=(i,j)=>{const d=add(V[i],V[j].map(neg));return same(dot(d,d),[4,0]);};
for(let i=0;i<12;i++)for(let j=i+1;j<12;j++)if(edge(i,j)){eds.push(add(V[i],V[j]));for(let k=j+1;k<12;k++)if(edge(i,k)&&edge(j,k))sol.push(add(add(V[i],V[j]),V[k]));}
const axes=L=>{const T=[];for(const v of L)if(!T.some(x=>parallel(x,v)))T.push(v);return T;};
function census(A){
 const W=[];for(let i=0;i<A.length;i++)for(let j=i+1;j<A.length;j++){const v=cross(A[i],A[j]);if(!W.some(u=>parallel(u,v)))W.push(v);}
 const hist={};let E=0,F=2;for(const w of W){const k=A.filter(a=>zero(dot(a,w))).length;hist[k]=(hist[k]??0)+1;E+=2*k;F+=2*(k-1);}
 return {axes:A.length,lineIntersections:W.length,hist,edges:E,regions:F};
}
const n=axes(V),r=axes(eds),s=axes(sol);
const T=[census(n),census(r),census(s),census([...n,...r,...s])];console.log({verts:V.length,edges:eds.length,faces:sol.length,T});
console.log([census([...r,...n]),census([...r,...s]),census([...n,...s])]);
if([...n,...r,...s].some(x=>![...n,...r,...s].some(y=>zero(dot(x,y)))))throw Error("interior axis");

```
