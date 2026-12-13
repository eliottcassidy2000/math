# The 1,1,1,5 tiling fiber hides an infinite-memory golden chain

A rooted tile is a tournament together with a directed Hamilton word, up to simultaneous relabeling. We take the **ordinary** unrooted tournament at the end, not the converse-merged class and not the arc-edit metagraph. The [original Rule 30 tiles](https://github.com/eliottcassidy2000/math/blob/dbb31b6cb145310355dc126e2c695b99e7844b1f/05-knowledge/results/rule30_intrinsic_odd_tournament_tower_eight_tiles_20261211.md) and [old pair-of-pants calculation](https://github.com/eliottcassidy2000/math/blob/0f7d0c14a6d8e067d75edef5e9cad3ef6a4546f2/05-knowledge/results/pair_of_pants_four_vertex_tilings_20261127/README.md) give the eight chord assignments. This note defines a sliding-window metagraph on those markings and gives an exact obstruction to forgetting them.

## 1. What the five tiles are

If T is an unrooted circuit board, its fiber is the set of directed Hamilton words modulo Aut(T). The automorphism action on a complete word is free. The transitive tournament has one word. The triangle with a source and the triangle with a sink each have three words, one orbit of the triangle's rotations. The only strongly connected four-vertex tournament is rigid (its two score classes of size two cannot be swapped internally without reversing an arc). Take the cycle 01230 and diagonals 0→2 and 1→3. Its five words are the four cuts of the cycle and the nonclosing path 1302. Hence the four sizes are 1,1,1,5. A path cut from a cycle stays in the closing orbit; the exceptional word does not. This explains why the count is five without treating the tiles as five tournament classes.

## 2. A recursive metagraph with exact gluing and mixing

At order n, the vertices of the new **sliding multigraph** are the marked n-tiles. Its edges are marked (n+1)-tiles, from their first n sites to their last n sites. Write d = 2,…,n−1 for the arc span along the word. The n−d backward bits on each span diagonal form a binary string. Sliding shifts each string left and supplies one fresh bit on the right. The new edge of span n, joining the discarded and incoming sites, is independent and contributes two parallel edges. Thus the rooted graph is exactly the direct product of binary de Bruijn graphs on strings of lengths 1,2,…,n−2, with every arrow doubled. This is not the graph obtained by flipping a single free arc.

Every path of t overlap steps glues all arcs of span at most n on n+t sites, and precisely those arcs. The missing bits of span greater than n give exactly 2^binom(t,2) completions on a word of length n+t. To invert, restrict the word to its consecutive windows. With fair independent fresh bits, the uniform measure on rooted states is stationary, and exact mixing takes n−2 steps from any tile: after that every stored bit is fresh; before that, the span-two diagonal still contains an initial bit. The distant long-arc sidecar is irrelevant to the local metagraph but needed to recover the full board.

## 3. Forgetting the root destroys Markovity at every finite order

At n=4 write (a,b,c) for the 13,14,24 backward bits of the marked path on positions 1,2,3,4. The shift is (a,b,c) → (c,b′,c′), with the two fresh bits fair. Let T,U,D,S respectively denote the transitive, source, sink and strong unrooted classes. The strong tiles are 010,011,101,110,111; grouped by the entering bit a (rows) and outgoing bit c (columns), they give

```
M_S = [[1,1],[1,2]] = [[0,1],[1,1]]².
```

The counts are literal probabilities after dividing by four. For any k≥0 compare two histories: 000 (transitive) followed by k copies of S, and 001 (the triangle below a source) followed by k copies of S. They are positive-probability histories because every displayed entry is positive. The initial marks in the two histories have outgoing bits 0 and 1 respectively. After the k strong emissions their conditional outgoing distributions are the two normalized rows of M_S^k. The difference in their probabilities of the next unrooted class being T is

```
det(M_S^k) / (4 × rowSum₀(M_S^k) × rowSum₁(M_S^k))
= 1 / (4 F_(2k+1) F_(2k+2)).
```

Here F₁=F₂=1. The factor 1/4 is the probability of the two zero fresh bits when the retained bit is zero. Thus the difference never vanishes, even when the two histories agree in an arbitrarily long recent unrooted suffix. The unrooted process is **not Markov of any finite order** under this natural lift. Yet in the stationary model, sets of observations separated by at least two time steps are independent: the two collections depend on disjoint fresh bits. The conditional memory, visible only after a shared strong run, decays as φ^(−4k) up to a constant. One binary seam state is both sufficient and necessary to keep the transitions as a stationary finite-state observer. This is an exact golden-ratio link, not a new nonperiodicity claim for Rule 30.

## 4. The arithmetic version of the same marked interface

The [October square-sum and graceful exchange audit](https://github.com/eliottcassidy2000/math/blob/0f7d0c14a6d8e067d75edef5e9cad3ef6a4546f2/05-knowledge/results/graceful_square_exchange_20261019.md) distinguishes preserving endpoints from merely preserving a graph. In the arithmetic slide, adjoining z at the right depends on the **actual terminal label** x, not the unrooted path: square-sum tests x+z for a square. With distinct labels, also retain which labels are used. On the same unordered edge {1,3}, extending by 6 works from terminal 3 but fails from terminal 1. This is different from merely counting embeddings.

Graceful extension needs an additional registry: the already used absolute differences. For example the partial paths 0,1,3 and 1,0,3 have the same used vertices and terminal 3, and are both rainbow in their edge differences. Append the unused label 5: the new color 2 is forbidden for the first and allowed for the second. For a tree, gluing rooted open branches with an injective label set requires the branch label sets to be disjoint off the joining root and the color sets to be disjoint; these conditions are sufficient for carrying forward the chosen partial labeling. They do not supply graceful labelings of arbitrary trees. The independent collision rule is why a single scalar count cannot replace the registry. See [Adamaszek's primary graceful-permutation enumeration](https://arxiv.org/abs/math/0608513) and the [archived signed edge-sum gauge](https://github.com/eliottcassidy2000/math/blob/0f7d0c14a6d8e067d75edef5e9cad3ef6a4546f2/01-canon/theorems/THM-2761-graph-edge-sum-discriminant-codegree-factorization-and-graceful-sign-gauge.md).

The old cut operation has a separate exact three-way comparison. A directed Hamilton cycle on n sites has n distinct cuts before automorphisms. An undirected square-sum cycle on distinct labels likewise has n unoriented square-sum cuts. A graceful path can be closed in the complete graph, but the closing difference duplicates exactly one old color, so **only two** cuts of that cycle are graceful (remove either edge of the duplicated color); this is the old double-end splice. The operation is the same, the acceptance test is not. None of these translations asserts equality of Hamilton counts, proves the Graceful Tree Conjecture, or gives a square-sum construction on a prescribed interval.

## Exact replay (JavaScript)
```js
const check=(x,s)=>{if(!x)throw Error(s)}, P=x=>x.length?x.flatMap((v,i)=>P(x.filter((_,j)=>i!==j)).map(y=>[v,...y])):[[]];
const V=[0,1,2,3], words=P(V), bit=(z,i)=>z>>i&1;
const chord=[[0,2],[0,3],[1,3]];
const arc=(z,a,b)=>a>b?!arc(z,b,a):b===a+1||!bit(z,chord.findIndex(([x,y])=>x===a&&y===b));
const label=(z)=>{const d=V.map(i=>V.filter(j=>i!==j&&arc(z,i,j)).length).sort().join('');
 return {'0123':'T','1113':'U','0222':'D','1122':'S'}[d];};
const size={},M=[[0n,0n],[0n,0n]];for(let z=0;z<8;z++){const s=label(z);size[s]=(size[s]??0)+1;if(s==='S')M[bit(z,0)][bit(z,2)]++;}
check(JSON.stringify(size)==='{"T":1,"D":1,"S":5,"U":1}','fiber sizes');
check(M.map(r=>r.join(',')).join('/')==='1,1/1,2','strong transfer');
const z=2, paths=words.filter(w=>w.slice(1).every((v,i)=>arc(z,w[i],v)));
check(paths.length===5&&paths.filter(w=>arc(z,w.at(-1),w[0])).length===4,'closed plus open');
const aut=words.filter(p=>V.every(i=>V.every(j=>i===j||arc(z,i,j)===arc(z,p[i],p[j]))));
check(aut.length===1,'rigidity');
let A=[1n,0n],B=[0n,1n],f=1n,g=1n;
for(let k=0;k<=50;k++){
 check(A[0]*B[1]-A[1]*B[0]===1n&&A[0]+A[1]===f&&B[0]+B[1]===g,'conditional memory');
 [A,B]=[A,B].map(r=>M[0].map((_,i)=>r[0]*M[0][i]+r[1]*M[1][i]));
 [f,g]=[f+g,f+2n*g];
}
let checks=0;
for(let n=3;n<=6;n++){
 const loops=Array.from({length:n-2},(_,j)=>n-2-j);
 const mul=(S)=>S.map((L,i)=>L.slice(1));
 let states=[loops.map(L=>Array(L).fill(0))];
 for(let j=1;j<=n-2;j++){
  states=states.flatMap(S=>Array.from({length:1<<loops.length},(_,mask)=>mul(S).map((L,i)=>[...L,bit(mask,i)])));
  checks++;const unique=new Set(states.map(S=>S.map(L=>L.join('')).join('/')));
  check(unique.size===2**loops.reduce((a,L)=>a+Math.min(L,j),0),'product digraph');
  if(j===n-2)check(states.length%unique.size===0,'mix');
  if(n===6&&j===4)break;
 }
}
console.log({size,M:M.map(r=>r.map(Number)),closed:4,open:1,memoryChecks:51,productChecks:checks});
```
