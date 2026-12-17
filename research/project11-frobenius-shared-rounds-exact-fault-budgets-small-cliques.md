# Exact shared Frobenius round counts beyond the tetrahedron

Use the [labeled shared-degree observation model](https://github.com/eliottcassidy2000/math/blob/56552d352992d6747dde0b62873fdf8845688949/research/project11-frobenius-common-extension-rounds-sperner-and-tetrahedron.md), in which at most two binary coordinates are active together at each place. Keep the labels on the returned point counts. Let r=2e+f+1 for e wrong counts and f erased rounds. The source gives the exact private-slot condition: each graph edge ij needs at least r rounds in which i is omitted and j included, and at least r with the opposite choices. There is no cutoff on the numerical extension degree. Repeated column types can be realized by *distinct* extension degrees by multiplying the degrees by successive powers of a spare prime outside the coordinate set.

The following counts are sharp for K_v, where each pair co-occurs at a named place:

| Active coordinates | Minimum shared rounds |
|---|---|
| 3 | 3r |
| 4 | 3r if r even; 3r+1 if r odd |
| 5 and 6 | ceil(10r/3) |
| 7 | 5 at r=1; ceil(7r/2) for r≥2 |
| 8 | 7r/2 for r=0 mod 4; (7r/2)+1 for r=2 mod 4; ceil(7r/2) for r=3 mod 4; 5 at r=1 |

No claim is made here for K8 at r≡1 mod 4 with r≥5, for arbitrary graphs with faults, for adaptive rounds, or for pooled unlabelled counts.

## Lower bounds with an equality check

Treat a round as a subset of vertices whose coordinate is omitted. If it has k omissions, it separates exactly k(v−k) unordered coordinate pairs. Each pair needs at least 2r separations, so
```
m floor(v²/4) ≥ 2r binom(v,2).
```
At equality every round is balanced and both directed differences have size exactly r. Thus all vertex omission counts agree. For v even, each round omits v/2 coordinates and therefore that common count equals m/2. An odd m cannot give equality.

For v=4 this rounds 3r up by one when r is odd. Furthermore at equality (r even), every column is a pair, each coordinate appears 3r/2 times and each pair is co-omitted r/2 times. Hence every optimum is exactly r/2 copies of the tetrahedron's six named edges, up to the order of rounds. For v=8, r≡2 mod 4 gives the same odd-m obstruction. At r=1 and v=7 or 8, four rounds have Boolean width 6 by the source's clean theorem; five suffice.

## Matching constructions

The following short banks concatenate: directed distances add, while their prime-degree implementations remain distinct by the spare factor described above.

- **Three or four coordinates.** Use the three singleton columns for K3. For K4 repeat the six tetrahedral edges (r−1[r odd])/2 times and add four singleton columns if r is odd.
- **Five or six coordinates.** For r=1, take the six weight-two codewords on four positions, one per coordinate. For r=2, restrict the seven Fano lines on seven vertices to six vertices: each pair meets in one line and each point has three incident lines. For r=3, use these ten triples on six vertices (digits name vertices): 012, 013, 024, 035, 045, 125, 134, 145, 234, 235. Every pair is in two and every vertex is in five. Repeat the ten-triple bank and add the r=1 or r=2 bank as needed. Dropping the sixth coordinate proves the same upper bounds for five.
- **Seven coordinates.** The Fano block costs seven at r=2. For r=3 use eleven cyclic translates of the quadratic residues {1,3,4,5,9} in Z/11 as the seven (or more) codewords: every two translates overlap in two of five positions. Equivalently, use columns of the same cyclic incidence matrix and keep seven rows. Even r uses the Fano block alone; odd r≥3 adds the cyclic block to an even remainder.
- **Eight coordinates.** At r=4 use the fourteen affine hyperplanes of F₂³ as columns. Each coordinate is in seven and each pair in three. At r=3 use eight rows of the same 11-point cyclic bank. At r=2 take eight of the fourteen hyperplane incidence vectors as *rows* of a length-eight code (their weights are four, intersections at most two). Concatenate with the r=4 block.

For one wrong reply and no erasures (r=3), four, five, and six active coordinates all need **ten** shared rounds; seven or eight need **eleven**. This does not reduce the number of separate field computations in each round.

The archived moves are [the tetrahedral shared-edge model](https://github.com/eliottcassidy2000/math/blob/56552d352992d6747dde0b62873fdf8845688949/research/project11-frobenius-common-extension-rounds-sperner-and-tetrahedron.md), [the Fano versus heptagon carrier distinction](https://github.com/eliottcassidy2000/math/blob/f2f94aa057181294d6f6b12fa98675ec2fcbf81e/research/fano-heptagon-selective-triangle-erasure-minima.md), and [the actual prime-array mixed-fault report frontier](https://github.com/eliottcassidy2000/math/blob/a1f1e729da4287f3b9ff601239c7577e1544ced6/research/gilbreath-seven-cells-six-xors-full-mixed-fault-frontier.md). The last one prices physical sensors and general XORs, not private Frobenius thresholds: its linear combinations cannot simply be installed as shared extension-degree probes.

## Replay

```js
const pair=(n,k)=>{const r=[];for(let b=0;b<(1<<n);b++)if(b.toString(2).replace(/0/g,"").length===k)r.push(b);return r};
const M=sets=>sets.map(s=>s.reduce((x,i)=>x|(1<<i),0));
const singleton=pair(4,1),tetra=pair(4,2);
const clean6=[...Array(4)].map((_,j)=>pair(4,2).reduce((s,m,i)=>s|((m>>j&1)<<i),0));
const rp=M([[0,1,2],[0,1,3],[0,2,4],[0,3,5],[0,4,5],[1,2,5],[1,3,4],[1,4,5],[2,3,4],[2,3,5]]);
const fano=[...Array(7)].map((_,j)=>M([[j,(j+1)%7,(j+3)%7]])[0]);
const diff=[1,3,4,5,9],paley=[...Array(11)].map((_,j)=>M([diff.map(i=>(i+j)%11)])[0]);
const bp=x=>x.toString(2).replace(/0/g,"").length%2;
const aff=Array.from({length:14},(_,j)=>[...Array(8)].reduce((w,_,i)=>w|((bp(i&(1+(j>>1)))===(j&1)?1:0)<<i),0));
const eight=Array.from({length:8},(_,j)=>aff.slice(0,8).reduce((v,m,i)=>v|((m>>j&1)<<i),0));
function check(cols,V,r){
 for(let i=0;i<V;i++)for(let j=0;j<V;j++)if(i!==j){
  const t=cols.filter(x=>(x>>i&1)&&!(x>>j&1)).length;
  if(t<r)throw Error([cols.length,V,r,i,j,t]);
 }
}
const rep=(x,n)=>Array.from({length:n},()=>x).flat();
for(let r=1;r<=25;r++){
 check([...rep(tetra,r>>1),...rep(singleton,r&1)],4,r);
 check([...rep(rp,Math.floor(r/3)),...(r%3===1?clean6:r%3===2?fano:[])],6,r);
 if(r>=2)check([...rep(fano,Math.floor(r/2)-(r&1)),...rep(paley,r&1)],7,r);
 if(r%4!==1)check([...rep(aff,Math.floor(r/4)),...(r%4===2?eight:r%4===3?paley:[])],8,r);
}
```
