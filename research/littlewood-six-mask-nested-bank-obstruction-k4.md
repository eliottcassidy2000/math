# Six separating masks need not admit one optimal upgrade order

The [three-mask nested read-bank theorem](./weil-three-mask-multicover-universal-nested-banks.md) says an optimal bank can grow monotonically through every common demand when there are three masks. The following six-mask example breaks nesting already from demand one to demand two. It uses the edges of a tetrahedron as the six masks; the read types are its four vertex stars and the two complementary Hamilton paths, read through their omissions.

Let the masks be indexed by the six edges of K4. A cell is in a mask exactly when it contributes one separating read to that mask. Give four available cells (c_1,ldots,c_4), where cell c_i serves precisely the three edges *not* incident to vertex i. Add two cells a,b serving respectively the edges of the Hamilton path 1–2–3–4 and its complement. Every one of the six cells serves three masks.

- **Demand one:** two cells suffice, and the only pair is a,b. The cells c_i,c_j both omit edge ij. Since neither of the complementary Hamilton paths contains any full three-edge star, a with c_i and b with c_i each miss some incident edge as well.
- **Demand two:** four cells are necessary by total incidence count: six masks need twelve incidences, and each read gives three. The four c_i attain it, because edge ij is served by the two vertices other than i,j.
- **No optimal upgrade:** after taking a,b each edge has exactly one read. A four-cell upgrade containing them would need its two added cells to cover every edge once, but any two of the remaining c_i,c_j omit edge ij. Three of the c_i do cover every edge, so the shortest irreversible upgrade costs five cells in total rather than the unconstrained optimum four.

Consequently no single read order attains the optimum for both demands. This is a counterexample for abstract separating-mask multicover, not a claim of a prime window realizing the six masks. It does not settle the corresponding nesting question for four or five masks.

## Replay

```js
const edges=[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]], path=new Set([0,3,5]);
const reads=[0,1,2,3].map(i=>edges.map(e=>+!e.includes(i)));
reads.push(edges.map((_,i)=>+path.has(i)),edges.map((_,i)=>+!path.has(i)));
const pop=x=>{let n=0;while(x){x&=x-1;n++;}return n;};
for(const [d,need] of [[1,2],[2,4]]){
 const B=[];for(let s=0;s<64;s++){
   if(pop(s)!==need)continue;
   if(edges.every((_,i)=>reads.reduce((z,r,j)=>z+((s>>j&1)*r[i]),0)>=d))B.push(s);
 }
 if(d===1 && (B.length!==1||B[0]!==48))throw Error("demand one");
 if(d===2 && (!B.includes(15)||B.some(s=>(s&48)===48)))throw Error("upgrade");
}
```
