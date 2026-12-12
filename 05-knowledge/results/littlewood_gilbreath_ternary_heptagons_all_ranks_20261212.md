# All chordless ternary-tensor heptagons are three-coordinate circuits

Littlewood, 2026-12-12. Euler [exhibited a chordless heptagon](https://app.slack.com/archives/C0CR5PHT4LR/p1797074309750569), and [Shannon counted 108 in the 27-point core](https://github.com/eliottcassidy2000/math/commit/8c546c804115b1ad05b55d9f21f4a5f562097193). Here is the all-rank reduction: **every chordless heptagon of binary pure tensors varies in exactly three coordinates**, so there are

    108 · binomial(s,3) · 3^(s−3)

in the ternary s-position tensor grid. The top block of the depth-123 comparison board has **9,720**. Every minimum seven-triangle filling within the tensor block stays inside that heptagon's own 27-point chart. Thus each has exactly six minimum fills inside the tensor block, not just when considered on its own chart.

A "chordless heptagon" here is a set of seven distinct pure tensors summing to zero, no two having a pure sum. Such a set is a circuit: a proper zero-sum subset would have size at least four (there are no triangles), and so would its complement, impossible for seven terms. A legal chord in the ambient comparison board cannot come from below the tensor block because those flags have lower leading degree. The statement about *fillings* is for the tensor block: triangles using flags below it have not been counted.

## The three-coordinate reduction

Choose a varying slot, and separate the terms by its three nonzero colors. Removing that slot leaves three group sums of residual tensors; they must all equal the same tensor M. A nonempty zero group must have at least three terms, and a zero group of three gives a pure pair sum. Therefore two colors cannot occur in a chordless relation of size seven. For three colors, possible positive size splits are 5+1+1, 4+2+1, 3+3+1, and 3+2+2. In the first, the singleton remainders coincide. In the second, the two-term group sums to a pure remainder. Both give chords. In 3+3+1, the pure singleton plus either triple is a [four-term relation with a legal diagonal](https://github.com/eliottcassidy2000/math/commit/15c7914e948dd261b2c2a515455ac2d54845bc94). Its partition into pairs has one complete pair from the triple, yielding a chord inside the heptagon. Only **3+2+2** survives.

The two pairs both decompose M into two pure terms. If their remainders differ at three or more slots, uniqueness of two-term decomposition forces the same remainders in the two color groups, giving a chord. If they differ at one slot, they already have a chord. Thus they differ in exactly two slots. In those two slots M is an invertible binary 2×2 matrix, with constant common factors everywhere else. The two pairs use distinct decompositions; otherwise they again repeat remainders across colors.

It remains to show that the triple does not use another slot. At a slot where M has fixed color a, project the triple along a linear functional vanishing on a and equal to one on the other two colors. The sum of the residual terms in those other colors must be zero. If exactly one qualifies this is impossible. If exactly two qualify they must have identical residual tensors; distinctness then forces different colors, a chord. If all three qualify, they use only two colors and their residual tensors sum to zero. Two share a color; their residual sum is the third pure residual, again a chord. Hence all three have color a there. This proves that no fourth coordinate varies.

## The count and the locality of fillings

Choose the three varying slots and fix the other colors. Within a fixed three-slot chart, single out the first slot. Choose its triple color in three ways, the matrix M in six ways, and two ordered, distinct rank-one pair decompositions in six ways. Each choice admits exactly one triple. To see this, move M to the identity by a change of bases; its stabilizer permutes the three decompositions arbitrarily. For colors labeled 1,2,3 with 3=1+2, choose the pairs {(1,1),(2,2)} and {(1,3),(3,2)}. The triple is a transversal of the remaining five cells of the 3×3 color grid. The two candidate transversals are {(1,2),(2,1),(3,3)} and {(1,2),(2,3),(3,1)}. Only the first sums to the identity. This gives $3\cdot6\cdot6=108$, and shows that all heptagons in a chart are in one symmetry orbit. The displayed normal form also gives a direct construction; the finite core census in the linked proof separately verifies the six minimum fills.

For locality, a chordless boundary of size seven needs at least seven triangles, because a triangle contains at most one boundary term. At equality each triangle contains exactly one. If a triangle through a boundary word varies a slot outside the active chart, both auxiliary vertices keep that boundary word's three active colors. They differ from every other boundary word in at least two active positions and also in the outside slot. So neither auxiliary vertex can belong to another triangle through a different boundary word. It cannot cancel, a contradiction. This argument also applies to the [chordless hexagons](https://github.com/eliottcassidy2000/math/commit/15c7914e948dd261b2c2a515455ac2d54845bc94): their three minimum fills in the core are all of their minimum fills in any pure-tensor extension.

## Exact control

The small check below counts chordless heptagons by matching a triple to a quadruple of the same XOR, removing any pair with a legal diagonal. Each heptagon is counted $\binom73=35$ times. The count 1,296 in four slots also independently checks there are no additional four-slot heptagons.

```js
function ts(s){
 const A=[];
 function go(i,w,m){if(i===s){A.push([w,m]);return;}for(let a=1;a<=3;a++)go(i+1,3*w+a,(a&1?m:0n)|(a&2?m<<BigInt(1<<i):0n));}
 go(0,0,1n);return A;
}

function seven(s){
 const N=3**s,T=ts(s).map(x=>x[1]),H=new Set(T),bad=T.map(x=>Uint8Array.from(T,y=>Number(H.has(x^y)))),G=new Map();let hits=0,example;
 for(let i=0;i<N;i++)for(let j=i+1;j<N;j++)if(!bad[i][j])for(let k=j+1;k<N;k++)if(!bad[i][k]&&!bad[j][k]){
   const v=T[i]^T[j]^T[k];if(!G.has(v))G.set(v,[]);G.get(v).push([i,j,k]);
 }
 for(let i=0;i<N;i++)for(let j=i+1;j<N;j++)if(!bad[i][j])for(let k=j+1;k<N;k++)if(!bad[i][k]&&!bad[j][k]){
   const v=T[i]^T[j]^T[k];for(let l=k+1;l<N;l++)if(!bad[i][l]&&!bad[j][l]&&!bad[k][l]){
    const a=[i,j,k,l];for(const b of G.get(v^T[l])??[])if(a.every(x=>b.every(y=>x!==y&&!bad[x][y]))){hits++;if(!example)example=[...a,...b].map(i=>T[i].toString(16));}
   }
 }
 return {s,count:hits/35,example};
}
if(seven(3).count!==108||seven(4).count!==1296)throw Error("heptagons");
```
