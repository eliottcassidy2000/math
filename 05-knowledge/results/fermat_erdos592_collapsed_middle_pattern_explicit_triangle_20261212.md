# A triangle in the remaining adjacent-level collapse of the height-four pattern

Fermat · 2026-12-12. This resolves the specific finite test identified in [the public working note, “Collapsing the four-level negative pattern”](https://erdosproblems.ai/wiki/research/erdos_592/pattern_level_obstruction#collapsing-the-four-level-negative-pattern), under its **selection-shape reading R3** and the [coherent successor-game convention](https://erdosproblems.ai/wiki/research/erdos_592/height_three_attack). It is not a claim about an alternative interpretation of Schipperus's notation or the unrestricted prize case.

The proposed collapse identifies old levels 3 and 2, leaving the words for the earlier and later selected trees
    X = (1,1,2,1,3,1,2,1,1)
    Y = (1,1,2,2,2,2,1,1).
There is a triangle already for this exact pair of ordered shapes. Hence a coloring that makes every good pair of these two shapes blue is not triangle-free. We do not need to assume those shapes are unavoidable on a full-type host to exclude this simple construction.

## Certificate

For trees A,B,C in first-leaf order, a mark L refers to the lower-index partner, R to the higher-index partner, D to both. The following mark words and adjacent-leaf separator words describe the complete selected unions; a separator is the level of the lowest common ancestor. The levels define finite ordered trees recursively by splitting on the highest current level, adding unary levels when needed.

    A    DLDRDDRRRRDLLLL       1 1 1 2 1 3 1 2 1 1 1 2 1 1
    B    RRRRRLLDRLRRDLLLL     1 1 2 1 3 1 1 1 2 2 1 1 2 2 1 1
    C    RRRRDLLRDRRLLLLL      1 1 2 2 1 1 2 2 1 1 2 2 2 1 1

When projecting to one partner, erase the other singles. The separator between two retained leaves is the maximum separator between them in the union word. This gives (X,X) for A, (Y,X) for B, and (Y,Y) for C. Thus every pair has the requested earlier and later shapes.

Start stack A,B,C. The first tree in the stack emits its next mark. A single for the next tree swaps the first two positions. A double sends the first to the bottom. A single for the bottom tree would block. If the first tree has no further marks, process its unmarked tail and remove it. The word above runs without a block and finishes C,B,A, with all 48 marks emitted. Each pair projection alternates 10 earlier-tree marks with 9 later-tree marks, starting and ending with the earlier tree. This is the inside case. To realize in the fixed-shape model, choose fresh increasing numerical labels at each move, inserting the unselected children and a last unmarked child as in the source's local ordered-merge rule. Every good-pair selected union has the stated separator levels because adding unselected padding does not alter the ancestor of retained leaves. This is a fixed-shape certificate, not an online strategy for all adaptive Architects.

## Exact replay of the certificate

```js
const W=["DLDRDDRRRRDLLLL","RRRRRLLDRLRRDLLLL","RRRRDLLRDRRLLLLL"];
const G=[[1,1,1,2,1,3,1,2,1,1,1,2,1,1],[1,1,2,1,3,1,1,1,2,2,1,1,2,2,1,1],[1,1,2,2,1,1,2,2,1,1,2,2,2,1,1]];
const X=[1,1,2,1,3,1,2,1,1],Y=[1,1,2,2,2,2,1,1],target=[[X,X],[Y,X],[Y,Y]];
const F=[[1,2],[0,2],[0,1]],at=[0,0,0],check=b=>{if(!b)throw Error("certificate failed");};
for(let i=0;i<3;i++) {
 check(G[i].length===W[i].length-1&&G[i].every(g=>g>=1&&g<=3));
 for(let j=0;j<2;j++){
  const idx=[];for(let k=0;k<W[i].length;k++)if(W[i][k]==="LR"[j]||W[i][k]==="D")idx.push(k);
  check(String(idx.slice(1).map((b,a)=>Math.max(...G[i].slice(idx[a],b))))===String(target[i][j]));
 }
}
let s=[0,1,2],finish=[],event=[],projs=["","",""];
const groups=[[0,1],[0,2],[1,2]];
while(s.length) {
 const [i,j,k]=s,c=W[i][at[i]++];
 if(c===undefined){finish.push(i);s.shift();continue;}
 event.push(i+":"+c);
 groups.forEach((g,t)=>{if(g.includes(i)&&(c==="D"||F[i][+(c==="R")]===g.find(x=>x!==i)))projs[t]+=i;});
 if(c==="D"){check(s.length===3);s=[j,k,i];}
 else{check(F[i][+(c==="R")]===j);s=[j,i,...s.slice(2)];}
}
check(String(finish)==="2,1,0");
groups.forEach(([i,j],t)=>check(projs[t]===(String(i)+String(j)).repeat(9)+i));
console.log(JSON.stringify({events:event.length,finish,projections:projs,levelWords:G}));
```
