# The Singer fifteen and actual Petersen carrying agree on exactly five steps

Read first the [marked Ogg/Mazur operators](https://github.com/eliottcassidy2000/abstract-structures/blob/9ff647183b464e682b249027434a0c1dc8ff097c/abstract-concepts/first25-ogg-mazur-petersen-marked-operators.md), the [Petersen determinant cover](https://github.com/eliottcassidy2000/math/commit/c0ba62490742b48a665217b8a39834ff1373f73e), and the [signed 3→5 geometric fold and face atlas](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/three_to_five_duality_berggren_platonic_petersen_faces_20261208.md).

The carrier has 15 vectors but three relevant kinds of motion: multiplication by a primitive element (one cycle), multiplication by its fifth power (five fiber triangles), and physical adjacency in the line graph of Petersen (determinant one). The first and third share exactly five edges; that overlap is attainable **inside** a genuine physical Hamilton cycle. Also, none of the physical Hamilton cycles retains the order-five norm-one rotation, but exactly eight do after adjoining the five fiber triangles.

## Uniform overlap and a sharp witness

Put q even, V=F_(q²), and choose bases so the alternating form over F_q is B(x,y)=Tr(x^q y). This is alternating in characteristic two, nondegenerate, and an area form by dimension two. Thus B(x,gx)=Norm(x)Tr(g). For a primitive g the trace is nonzero and each nonzero norm has exactly q+1 preimages. The primitive step traverses a length q²−1 cycle, of which exactly q+1 edges are B=1. Its (q+1)-st power is a generator of the scalar subgroup F_q^×; each scalar cycle stays on one projective line and has length q−1. In particular at q=4 the primitive cycle has five physical edges, while the fifth-step triangles have none. This counts the overlap of named edge sets, not just the cardinalities.

Use F16=F2[g]/(g⁴+g+1), and index g^i by i modulo 15. The five physical edges of the primitive cycle start at 0,3,6,9,12. A physical Hamilton cycle attaining all five is
```
0, 1, 4, 3, 7, 6, 8, 14, 5, 12, 13, 10, 9, 11, 2, 0.
```

## The transverse fivefold symmetry

Let ζ be a generator of the norm-one order-five group. Write x=lζ^i with l in F4^×; l labels the three orbits. Let ω=ζ+ζ⁻¹, so the traces at phases ±1 and ±2 are ω and ω², in some order, while the trace at phase zero is zero. The trace identity follows by dividing 1+ζ+ζ²+ζ³+ζ⁴=0 by ζ². Between labels l and m the physical increments have Tr(ζ^d)=1/(lm). Thus between the three distinct orbit labels the physical quotient is a path: 1 is joined to ω and ω², whereas ω and ω² cannot meet. The orbit quotient of an invariant Hamilton cycle must instead be a triangle: an order-five symmetry of a fifteen-cycle acts by a shift of three, six, nine, or twelve positions, giving three distinct orbits on adjacent positions mod 3. This proves the obstruction even though physical Hamilton cycles exist.

Adjoin the collinear fiber edges. They give a phase-zero choice between each pair of distinct l labels. The two old quotient directions give choices 0, ±1 and 0, ±2, and the third direction only 0. Fix one orientation around this quotient triangle. A lifted cycle is connected iff the sum of phases is nonzero mod 5. Only the all-zero assignment fails, giving eight unoriented invariant Hamilton cycles: four use one phase-zero side in each period (five fiber edges total), and four use two (ten). No starting-point multiplicity remains because the phases specify the whole orbit of each edge.

The Ogg levels or rational torsion categories cannot be invariant under the order-five rotation: their sizes 6+5+4 and 5+6+4 are not unions of 5-element orbits. Even if all labels may be reassigned, two sites must change category under that rotation, and two is sharp (two constant orbits and a split 4+1 orbit). Geometric E[5] **line pairs** still give an honest group-equivariant domain dictionary; its arbitrary arithmetic colorings do not become equivariant.

## What this does and does not lift

If q=2^(2^j), the quotient period q+1 is precisely the j-th Fermat number. It is a cyclic projective clock whether its period is prime or composite. In particular the same construction gives the composite period 2^32+1, so this clock cannot prove there is no further Fermat prime. The [archive Gaussian/Berggren criterion](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/fermat_bott_simplex_pollock_20261209.md) retains a different mark that *does* discriminate: uniqueness of the primitive hypotenuse address. The same source's Pollock two-summand local theorem says every residue already occurs as a sum of two tetrahedrals, so separately matching ternary residues is not the missing positive integral five-term lift. For the planar/spherical contact, the existing 2+1+2 signed duality fold is exact on classes; the dodecahedron→Petersen antipodal cover is exact on incidences. Those are different operations.

## Replay (Node)

The replay also gives 160 physical Hamilton cycles and four each at the two stated invariant counts after completion; histogram keys count fiber edges.
```js
const q=16;
function mul(a,b){let r=0;while(b){if(b&1)r^=a;b>>=1;a<<=1;if(a&16)a^=19;}return r;}
const g=[1];for(let i=1;i<15;i++)g.push(mul(g.at(-1),2));
const tr=x=>x^mul(mul(x,x),mul(x,x));
const E=(i,j)=>i!==j&&tr(mul(g[(4*i)%15],g[j]))===1;
const F=(i,j)=>i!==j&&(i-j)%5===0;
function search(full){
 let hist={}, by={}, best=-1,w=null;
 const p=[0];function dfs(t,mask,ph,ol){if(p.length===15){if(p[1]>t||!(E(t,0)||(full&&F(t,0))))return;
 ph+=+F(t,0);ol+=+(t===1||t===14);if(ol>best){best=ol;w=p.slice();}
 hist[ph]=(hist[ph]??0)+1;
 const map=new Set(p.flatMap((v,i)=>{let u=p[(i+1)%15];return [v*15+u,u*15+v]}));
 if(p.every((u,i)=>map.has(((u+3)%15)*15+((p[(i+1)%15]+3)%15))))by[ph]=(by[ph]??0)+1;return;}
 for(let s=1;s<15;s++)if(!(mask>>s&1)&&(E(s,t)||(full&&F(s,t)))){p.push(s);dfs(s,mask|(1<<s),ph+(+F(s,t)),ol+(+([1,14].includes(Math.abs(s-t)))));p.pop();}}
 dfs(0,1,0,0);return {hist,by,best,w};}

const a=search(false),b=search(true);
if(a.best!==5||a.hist[0]!==160||Object.keys(a.by).length)throw Error('physical');
if(JSON.stringify(b.by)!=='{"5":4,"10":4}')throw Error('norm rotation');
console.log(a,b);
```
