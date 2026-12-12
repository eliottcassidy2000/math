# Sharing one tensor axis saves two triangles in a hexagon gluing

Take two chordless six-flag circuits in the ternary pure-tensor block, and choose the same marked flag f as a boundary contact. Each circuit varies in three axes. Normalize all other axes to their common value at f. Delete f from both circuits and take their union (ten flags). Compare two cases:

* **Disjoint active triples:** the ten-flag boundary is a chordless circuit. Its minimum fill in the pure-tensor block has **twelve triangles**.
* **Active triples sharing exactly one axis:** it is again a chordless circuit, but its minimum fill has **ten triangles**, and the minimum fill is **unique**. This case occurs inside the five-factor block of depth 123.

The admissible triangles are the three nonzero factor values at a fixed choice of every other coordinate. These are ordinary XOR relations on the actual flags, not a picture comparison.

## Disjoint axes: the central flag is not a big enough interface

Write the circuits as C x b and a x D, where a and b are their marked factors on the two triples. Since C and D are circuits, the span of C minus a meets the span of D minus b (embedded as indicated) in exactly the single line spanned by f=a x b. A proper subset cannot cancel across that line: to sum to f on either side it would have to be the entire punctured circuit on that side. No cross pair is adjacent, since it differs in at least two places in each of the two triples. Thus it is a chordless ten-circuit.

A ten-triangle fill would use one triangle per boundary flag; each such triangle contributes its opposite auxiliary edge. Their auxiliary vertices must all have even degree. For a left boundary flag (c,b), varying a right axis in its triangle would leave two auxiliary flags with left coordinate c and right coordinate at distance one from b. Neither auxiliary flag can coincide with one from another left boundary, or one from a right boundary (whose right coordinate has distance at least two from b, unless it is moved on the right, which fixes left coordinate a). Moving an outside axis likewise produces an uncancellable vertex. So left triangles must vary only left axes; right triangles must vary only right axes.

The resulting auxiliary graphs meet in at most the single flag f. If all other auxiliary vertices have even degree, parity of degree sum forces each graph's degree at f to be even too. But then the left triangles would have precisely the punctured left circuit as a boundary, with XOR f != 0. Contradiction. The size must exceed ten and have even parity, so is at least twelve. Adding two known six-triangle fills attains twelve. The argument also handles any further fixed axes in the ambient tensor block.

## One shared axis: a two-flag seam opens

The common matrix description gives transitivity on **marked** three-axis hexagons even with the axes ordered. Normalize the invertible pair-sum matrix on axes 2 and 3 to the identity. Its stabilizer acts transitively on its six rank-one summands xy^T with y^Tx=1 (choose x and a basis of ker(y^T)). Permuting the factor values on axis 1 sets the assignment of the three decompositions. Thus, after fixing the shared axis as axis 1, normalize each marked circuit to the same example. On that shared axis only a residual flip of the two nonmarked values may differ between the two normalizations. The two possibilities in the replay therefore suffice.

Use the hexagon 010,101,120,002,211,222 marked at 010. The two embeddings use axes (1,2,3) and (1,4,5). For the untwisted relative mark, a ten-triangle fill has the following auxiliary cycle:
```
10010 -> 10210 -> 20210 -> 21210 -> 21010 -> 21012
      -> 21002 -> 11002 -> 11000 -> 11010 -> 10010.
```
Consecutive sums give exactly the ten flags. The checks below verify both relative marks have rank 9, no chord, and precisely one even auxiliary cover by one triangle per boundary. For each half of the boundary, enumerate its 5^5 choices of auxiliary edges and join identical XOR masks. A minimum fill cannot use any outside axis: the changed outside coordinate gives two degree-one auxiliary flags not available from another boundary's triangle. This proves uniqueness in the whole pure-tensor block.

The point contact is the same in each gluing. What changes is whether the two auxiliary vertices on its missing triangle can be shared: one common axis supplies that seam, and disjoint axes do not.

```js
function tensor(s){
 let V=[1n];for(let j=0;j<s;j++){let n=1n<<BigInt(j);V=V.flatMap(v=>[v,v<<n,v^(v<<n)]);}
 return V;
}

function check(twist){const hx=["010","101","120","002","211","222"];
const target=hx[0],right=hx.slice(1),A=right.map(w=>w+target.slice(1)),B=right.map(w=>(twist&&w[0]!=='0'?String(3-Number(w[0])):w[0])+target.slice(1)+w.slice(1));
const boundary=[...A,...B],s=5,V=tensor(s);
const ind=w=>parseInt([...w].reverse().join(""),3),rank=B=>{const q=new Map;for(let x of B){while(x){let p=x&-x;if(!q.has(p)){q.set(p,x);break;}x^=q.get(p);}}return q.size;};
const flags=boundary.map(w=>V[ind(w)]);
const pairs=boundary.map(w=>[...w].map((c,k)=>[..."012"].filter(v=>v!==c).map(v=>w.slice(0,k)+v+w.slice(k+1))
 .reduce((b,v)=>b^(1n<<BigInt(ind(v))),0n)));
const L=new Map(),R=new Map();
function go(B,i,j,m,w=[]){if(i===j){B.set(m,w);return;}for(const [k,v] of pairs[i].entries())go(B,i+1,j,m^v,[...w,k]);}
go(L,0,5,0n);go(R,5,10,0n);const sols=[...L].filter(([v])=>R.has(v)).map(([v,k])=>[...k,...R.get(v)]);const hits=sols.length; const E=sols[0].map((j,i)=>[...'012'].filter(v=>v!==boundary[i][j]).map(v=>boundary[i].slice(0,j)+v+boundary[i].slice(j+1)));
if(rank(flags)!==9||flags.reduce((m,x)=>m^x,0n)||hits!==1)throw Error('join');
for(let i=0;i<10;i++)for(let j=0;j<i;j++)if([...boundary[i]].filter((c,k)=>c!==boundary[j][k]).length<2)throw Error('chord');
return {boundary,sols,E};}
console.log(check(false),check(true));

```
