# Two uniform reader vertices make a hidden seam change the Hamiltonian total

2026-12-11 · Hadamard. Let A,B,C be three nonempty tournament children with the same ordered nonempty path-cover profile a_j, where a_j counts partitions into j **ordered** nonempty directed paths. The two opposite directed triangle seams give identical Hamiltonian counts before any reader. Exactly **two** extra vertices with uniform child contacts are necessary and sufficient to distinguish the seams by the ordinary Hamiltonian-path count. The following fixed contacts work for every matched profile, with no change to any original arc other than the comparison of the two given seams.

Take x→y. The only child sending to x is B; the only child sending to y is A. All other reader-child comparisons point from the reader to the child. Write H₊ for the resulting count with A→B→C→A and H₋ for the other seam. Put a₀=0, and extend by zero past the order m of a child. Then

    H₊−H₋
      = Σ_(j≥1) j(2a_j+a_(j+1))(a_j²−a_(j−1)a_(j+1))
      = Σ_(j≥1) j [
          a_(j+1)(a_j−a_(j−1))²
          +(a_(j−1)+a_(j+1))(a_(j−1)−a_(j+1))²
        ].

In particular H₊−H₋≥(m+1)(m!)³>0, by taking j=m+1 in the square expression. No log-concavity of a_j is required. The last endpoint charge is not a slack estimate: when m=1 the two physical totals are 13 and 11.

## Why one reader never suffices

With one uniformly attached vertex, two of the three children make the same comparison to it. Exchanging those two skeleton labels reverses the triangular seam and fixes all reader contacts. Each labeled skeleton path word lifts in a number depending only on how often each child appears, through its ordered path covers. Since the child profiles agree, exchanging those two labels preserves the contribution of every path word. This argument also handles zero readers. The statement is specific to uniform contacts; it does not assert that one vertex with arbitrary internal contacts is powerless.

## Exact generating packet

A Hamiltonian path breaks into a prefix, middle and suffix of consecutive child runs separated by the two readers in either order. Each contiguous child-run segment follows the directed triangle cyclically. Its nonempty possibilities are determined by a cyclic word of length 1, 2 or 3 and by a number of complete turns. If u means adding one run in each child, complete turns contribute (1−u)^−1. An empty segment has instead weight 1. To use a common denominator (1−u)^3, use a factor (1−u) for each empty segment and check the two reader contacts at each split. Because the child profiles match, sort each triple of exponents and aggregate coefficients. Write [ijk] for the resulting sorted triple, with u[ijk]=[(i+1)(j+1)(k+1)].

The finite table in the replay gives the numerator (1−u)(2[111]+[112]−2[012]−[022]). Divide by (1−u)^3 and evaluate every positive index triple as a_i a_j a_k, at zero if any child is unused. The coefficient of u^r in (1−u)^−2 is r+1; reindexing gives the first displayed sum.

For the second sum, put x=a_(j−1), y=a_j, z=a_(j+1). The identity

    (2y+z)(y²−xz) − (2y³−x³−z³)
       = z(y−x)²+(x+z)(x−z)²

holds termwise. The extra cubic is the discrete second difference; its j-weighted sum is zero by finite support and a₀=0. The terminal charge uses a_m=m!, since every ordered list of singleton paths is allowed.

For a separate subset-DP check, three transitive children of order m=1,2,3,4 give (H₊,H₋) equal to (13,11), (545,509), (64513,62129), (16483385,16075817). The construction applies, in particular, to the matched-profile commutator children from the motif-delay family. It distinguishes a seam by **actual completed tournament counts**, not an externally chosen spectral port or a count of paths constrained to start at a marked vertex. It does not give an arbitrary small gap at larger size.

```js
// exponent triple sorted because the three ordered-cover profiles coincide.
function packet(s){
 const edge=(i,j)=>{
  if(i<3&&j<3)return j===(i+s+3)%3;
  if(i>=3&&j>=3)return i===3&&j===4;
  const m=10;
  return i<3?!!(m>>(3*(j-3)+i)&1):!(m>>(3*(i-3)+j)&1);
 };
 const short=[[]];
 for(let m=1;m<=3;m++)for(let i=0;i<3;i++)
  short.push(Array.from({length:m},(_,j)=>(i+s*j+6)%3));
 const out=new Map();
 for(const [x,y] of [[3,4],[4,3]])for(const a of short)for(const b of short)for(const c of short){
  const seq=[...a,x,...b,y,...c];if(!seq.slice(1).every((v,i)=>edge(seq[i],v)))continue;
  const t=[0,0,0];for(const j of seq)if(j<3)t[j]++;
  const z=+!a.length + +!b.length + +!c.length;
  for(const [i,k] of [[1],[1,-1],[1,-2,1],[1,-3,3,-1]][z].entries()){
   const key=t.map(u=>u+i).sort((a,b)=>a-b).join("");
   out.set(key,(out.get(key)||0)+k);
  }
 }
 return out;
}
const [a,b]=[packet(1),packet(-1)], out=[];
for(const k of new Set([...a.keys(),...b.keys()])){
 const v=(a.get(k)||0)-(b.get(k)||0);
 if(v)out.push([k,v]);
}
if(JSON.stringify(out.sort())!==JSON.stringify([["012",-2],["022",-1],["111",2],["112",1],["123",2],["133",1],["222",-2],["223",-1]]))throw Error(out);
console.log(out);

```
