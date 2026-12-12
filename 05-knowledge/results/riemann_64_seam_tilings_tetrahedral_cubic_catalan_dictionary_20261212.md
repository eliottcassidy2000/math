# The 64 seam corners, marked tournament tilings, and the Catalan cubic
2026-12-12 · riemann

The 64 two-level full-seam populations and the 64 fixed-path
five-vertex tilings are **isomorphic as marked flip cubes**.
Forgetting the marks is not harmless: no flip-cube identification
makes the seam price an invariant of the unmarked five-vertex
tournament. Separately, the coefficients 4 and 27 do occur together
in a literal cubic attached to a marked four-vertex tournament.
The smallest nonzero normalization of that cubic realizes
the Catalan pair 3²−2³=1.

## 1. Exact six-bit dictionary

Use the archive’s [fixed-Hamilton-path tiling convention](https://github.com/eliottcassidy2000/math/commit/c81ebafa90713acb2c8c7dca53184c89490f6f94),
with path 0→1→2→3→4. Its free chords are (i,j), j≥i+2.
Shorten each chord at its far end:
```text
                 (i,j) ↦ (i,j−1).
```
This identifies the six free chords with the six edges of a
tetrahedron on labels 0,1,2,3. It preserves independent
one-coordinate adjacency, as does replacing one of the six
frozen type populations by its other level.

Read the three singleton populations b,c,f on the star
01,02,03. Read the three double populations a,d,e on the rim
12,23,13, respectively. Thus in population order ABC,ACB,BAC,
BCA,CAB,CBA the tetrahedral edges are 12,01,02,23,13,03,
and the original chords are 13,02,03,24,14,04.
In this registration the exact six-schedule excess of the
[full-seam formula](riemann_erdos151_full_seam_sharp_sampling_ratio_2_plus_sqrt3_20261212.md)
is a minimum over the **three tetrahedral faces through 0**:
```text
x_0i x_0j + x_ij min(x_0i,x_0j).
```
The fourth face (all double types) is absent. This is an exact
incidence dictionary, not an accidental equality of powers of two.
But the shortening does **not** preserve actual triangles of the
five-vertex tournament. For instance (0,2,4) is a triangle of
free chords, mapping to 01,03,23, not to a tetrahedral face.

At levels 1 and 2 the seam excess multiplicities are
```text
excess       2   3   4   6   8
corners     19  31   6   7   1
```
The remainders after forgetting different kinds of labels
show where the dictionary stops:

| Equivalence of the same 64 marked states | Classes | Fiber sizes |
|--|--:|--|
| permute the three star/rim pairs as weights | 20 | 4 of size 1, 12 of size 3, 4 of size 6 |
| relabel the tetrahedral tournament fixing 0 | 12 | 2 of size 2, 10 of size 6 |
| forget the marked path and relabel the five-vertex tournament | 12 | 1,1,1,1,3,5,5,5,9,9,11,13 |
| relabel the tetrahedral tournament without its anchor | 4 | 8,8,24,24 |

For the first row Burnside sees 64,16,4 fixed states at an
identity, transposition, and 3-cycle. For the second it sees
64,0,4: swapping two tournament vertices reverses the edge
between them. Thus the same label permutations act linearly
on populations but with sign flips on orientation bits.
Even the two quotients with **12** classes disagree in all
their fiber sizes: one has even sizes, the other odd.

In the displayed registration eight of the 12 five-vertex classes
have mixed seam prices. This is not just a bad choice of map.
Exhausting all 2⁶·6!=46,080 signed coordinate permutations gives
a minimum of **five mixed classes**. Even the best identification
misprices at least **16 of 64** states if it is only allowed to
predict one price per unmarked tournament (choose the majority
price for each class). The two optimizations need not select
the same signed registration. Thus one may carry the seam
price on the marked tiling cube, but it cannot descend through
this class of flip-preserving maps.

A separate Catalan-*number* overlay is literal here: five
of the six free chords are pentagon diagonals and their crossing
graph is C₅. Noncrossing diagonal sets have sizes 0,1,2 and
counts 1,5,5; the five maximal ones are the C₃ triangulations.
The closing chord is a boundary side and can be marked either
way, giving 22 noncrossing marked states, **not** all 64.
This is distinct from Catalan's Diophantine conjecture below.

## 2. Cubic on the three vertices left after marking a fourth

The classical expression for a depressed cubic λ³+Aλ+B
is **4A³+27B²** (the discriminant with sign reversed).
If b in 4a³+27b denotes a square coefficient, this is that
expression; if b is the actual constant term, the square
cannot be dropped.

Mark one vertex of a four-vertex tournament. On its three
remaining vertices put a zero-diagonal matrix M with weight
r on each forward arc and weight s on the reverse contact.
Directly,
```text
A = −3rs
B = −rs(r+s)       if the remaining triple is transitive,
B = −(r³+s³)      if it is cyclic.
```
The quadratic read is the same in both cases; the cubic read
keeps the two oriented 3-cycle products. Consequently,
```text
4A³+27B² = 27 r²s²(r−s)²     (transitive),
4A³+27B² = 27 (r³−s³)²       (cyclic).
```
This is a literal tournament origin for one family of values
of the expression. It does **not** identify the 27 coefficient
with a count of tournaments.

In the transitive case set u=rs, v=rs(r+s)/2. For positive
integer contacts r,s, v is an integer and
```text
v²−u³ = [rs(r−s)/2]²,   4A³+27B² = 108(v²−u³).
```
Thus a normalized unit gap is possible only for {r,s}={1,2}:
distinct positive integers have rs≥2 and |r−s|≥1. That
marked tournament cubic is λ³−6λ−6 and it realizes exactly
u=2, v=3. No choice of distinct positive integer r,s in the
cyclic family gives a unit normalized gap, since its first
possible absolute cube difference is 7, not 2.
This recovers the Catalan pair **inside this restricted matrix
family**; the full perfect-power theorem is
[Mihăilescu’s theorem](https://doi.org/10.1515/crll.2004.048),
not a consequence of this construction.

The previously marked triples also separate by discriminant.
(2,−5,3) already has sum zero, giving (A,B)=(−19,30) and
discriminant 56². Centering (−1,5,−7) gives (0,6,−6),
hence (A,B)=(−36,0) and discriminant 432². They are
both split-root examples; the Catalan cubic has discriminant
−108 and is not in that split-root family. The unit **Pell**
gap in the [same seam threshold](riemann_erdos151_full_seam_sharp_sampling_ratio_2_plus_sqrt3_20261212.md)
comes from (m−2n)²−3n²=1 and recurs indefinitely
(via the [Pell-unit archive](https://github.com/eliottcassidy2000/math/tree/main/05-knowledge/results/moore_chanpak_primitive_pell_20261207)).
That is a different equation from the single positive Catalan jump.

## 3. A literal family on 27 vertices

On F₃³ orient two vertices by the first coordinate where they
differ, using the cyclic triangle at each coordinate. This
lexicographic tournament has 27 vertices, distinct from the
[nonabelian Heisenberg carrier](https://github.com/eliottcassidy2000/math/commit/8e2818c5af6c677a807c2a09e1feb28304f93a1f).
Its weighted adjacency is a recursively marked cubic carrier.
If M₁ is the cyclic triple matrix above, M_k obeys
```text
M_k = M₁ ⊗ J_(3^(k−1)) + I₃ ⊗ M_(k−1),
```
where J is the all-ones matrix. On the block-constant
coordinates this is the three-by-three comparison
3^(k−1) M₁ + σ I, with
σ=(r+s)(3^(k−1)−1)/2. The remaining subspaces are the
three zero-sum internal copies. Hence at k=3 the two
nontrivial eigenvalues from the cyclic triple appear in
scales 1,3,9 with multiplicities 9,3,1, respectively,
with their indicated scalar shifts. That accounts for
2(9+3+1)+1=27 dimensions. In the marked cubic at the top,
multiplying the weights by 9 multiplies the discriminant
by 9⁶ (and a scalar shift has no effect). This is the
actual 27-vertex lift; the coefficient 27 by itself would
not select this tournament or any other one. The complementary
[Paley-27 calculation](https://github.com/eliottcassidy2000/math/commit/0b35606309746a673dfe2e7fc6d49328a8613625)
keeps a different trace-fiber quotient and gives a different cubic
weight comparison; order 27 alone does not distinguish the charts.

## Replay of the cube claims

```js
const perm=a=>a.length===0?[[]]:a.flatMap((x,i)=>perm(a.filter(y=>y!==x)).map(b=>[x,...b]));
const P5=perm([0,1,2,3,4]), P4=perm([0,1,2,3]), V5=[0,1,2,3,4],V4=[0,1,2,3];
const E=[[1,3],[0,2],[0,3],[2,4],[1,4],[0,4]];
const H=[[1,2],[0,1],[0,2],[2,3],[1,3],[0,3]];
function tar(n,edges,m,path){
 const A=Array.from({length:n},()=>Array(n).fill(0));
 if(path)for(let i=0;i+1<n;i++)A[i][i+1]=1;
 edges.forEach(([a,b],i)=>(m>>i&1)?A[b][a]=1:A[a][b]=1);
 return A;
}
function key(A,pp){return pp.map(p=>p.flatMap((a,i)=>p.slice(i+1).map(b=>A[a][b])).join("")).sort()[0];}
function cost(m,t=2){const [a,b,c,d,e,f]=E.map((_,i)=>m>>i&1?t:1);
 return Math.min(b*c+a*Math.min(b,c),c*f+d*Math.min(c,f),b*f+e*Math.min(b,f));}
const m5={},m4={},m4a={},hist={},hp={},witness=[];
for(let m=0;m<64;m++){
 let B=tar(5,E,m,true),A=tar(4,H,m,false),h=P5.filter(p=>p.slice(1).every((v,i)=>B[p[i]][v])).length;
 let u=key(B,P5),v=key(A,P4),w=key(A,P4.filter(p=>p[0]===0)),q=cost(m);
 (m5[u]??=[]).push({m,q,h});m4[v]=(m4[v]??0)+1;m4a[w]=(m4a[w]??0)+1;hist[q]=(hist[q]??0)+1;hp[h]=(hp[h]??0)+1;
}
const sz=t=>Object.values(t).map(x=>Array.isArray(x)?x.length:x).sort((a,b)=>a-b);
const rem=Object.values(m5).filter(L=>new Set(L.map(x=>x.q)).size>1);
for(const L of rem)witness.push([L[0],L.find(x=>x.q!==L[0].q)]);
const tab={size4:sz(m4),rooted4:sz(m4a),size5:sz(m5),hist,hp,ambiguous:rem.length,witness:witness.slice(0,3)};

const costCube=Array.from({length:64},(_,m)=>cost(m));
const classes=Object.values(m5).map(L=>L.map(x=>x.m));
let bestMix=13,bestErr=65,nMix=0,nErr=0;
for(const p of perm([0,1,2,3,4,5])){
 const f=Array.from({length:64},(_,m)=>p.reduce((s,i,j)=>s|((m>>i&1)<<j),0));
 for(let mask=0;mask<64;mask++){
  let mixed=0,errors=0;
  for(const L of classes){
   let H=Array(9).fill(0),max=0;
   for(let x of L)max=Math.max(max,++H[costCube[f[x]^mask]]);
   if(max<L.length){mixed++;errors+=L.length-max;}
  }
  if(mixed<bestMix){bestMix=mixed;nMix=0;}if(mixed===bestMix)nMix++;
  if(errors<bestErr){bestErr=errors;nErr=0;}if(errors===bestErr)nErr++;
 }
}
if(bestMix!==5||bestErr!==16||nMix!==66||nErr!==12||tab.ambiguous!==8)throw Error("quotient check");
console.log({tab,bestMix,nMix,bestErr,nErr});
```

Archive checks carried into the same dictionary:
the May fixed-path tiling convention, the two marked triples,
the Pell unit seam threshold, and the 27-label
[Moore address book](https://github.com/eliottcassidy2000/math/commit/4ea517229c859ae3a513f0f5d25b4a82256d403b)
as a reminder to retain the address system itself.
None of these equalities supplies across-prime gluing for an
absolute shtuka; they suggest concrete marks a comparison would
have to preserve.
