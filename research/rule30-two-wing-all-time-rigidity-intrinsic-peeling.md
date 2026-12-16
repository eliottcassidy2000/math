# All-time rigidity and intrinsic peeling of the bare Rule 30 tournament

This resolves the unbounded **rigidity and canonical-parent** question in [Euclid's two-wing tournament](https://github.com/eliottcassidy2000/abstract-structures/commit/6250653b02ce380fb4d17bcec8d6e856e7f71472) without assuming the preceding score multiset. The unique pair matching that score multiset is a different question and is not claimed beyond Euclid's finite check.

Use the same Rule 30 fold. At time t the vertices are −t,...,t. Each wing follows increasing order, with −a→0→+b. The cross edge −a→+b is 1 iff row max(a,b) has a 1 at its coordinate b−a (natural row index max(a,b)+b−a).

**Theorem.** Every bare board is rigid, including early times. For t>=6 its unlabeled directed graph canonically recovers the central vertex, the two ordered wings, the whole cross-bit matrix, and therefore the parent obtained by deleting the outermost member of each wing.

## Rule 30 enters only in a five-bit fringe

Use left-edge array indices k>=0. If x is a row's left-edge vector, then the next row reads x[k−2] XOR (x[k−1] OR x[k]), with missing positions zero. Its first five entries evolve independently of the rest. At time 4 they are 11001. They then repeat the two-cycle 11001,11011, so in particular the bit at index 4 is **always 1** for rows 4 and later.

The three fixed sites −3,0,+4 form a directed triangle: −3→0→+4 and +4→−3 (row 4 index 5 is 0). For *every* a>=5, the vertex −a beats all three. The edges to −3 and 0 are within the ordered left wing, and its edge to +4 reads precisely the permanent 1 at left-edge array index 4. Consequently no such negative vertex has a transitive out-neighborhood. This is one fixed witness, not an unbounded score search.

For the four remaining negative vertices, the following are triangles entirely in their **in**-neighborhoods already at time 6:
```
−1, −2: (−6,−3,+6)
−3:     (−6,−5,+5)
−4:     (−6,−5,+3)
```
They persist, since every later board keeps the induced earlier board.

## Intrinsic recognition

In the unmarked graph select vertices whose in-neighborhood and out-neighborhood are both transitive. This predicate is invariant under relabeling. The central vertex qualifies. By the triangles above, from time 6 on every qualifying vertex lies in {0,+1,...,+t}, itself a transitive ordered set. Its unique source is therefore the centre, regardless of how many other vertices qualify. Its in- and out-neighbors give the two wings as named sets. Both are transitive, so their orders are unique, including the first negative and last positive vertices to delete. Every automorphism fixes the centre and both wing orders, proving rigidity. For times 0–5 a finite invariant refinement suffices: starting with one color, refine each vertex by its old color and the numbers of outgoing edges to each color. The class counts reach the board size as checked below, so these boards are also rigid and can be recognized from the finite templates.

For a board promised to be the fold, this gives peeling without comparing the preceding scores. On arbitrary input one can test the resulting canonical matrix against the Rule 30 recurrence to decide membership, rather than purporting to peel every tournament. Neither this proof nor its replay claims that some other deletion never accidentally gives the same score histogram, or makes a statement about prime-gap values.

```js
const ROW=[[1]];
const step=(r,n)=>Array.from({length:n},(_,k)=>(r[k-2]||0)^((r[k-1]||0)|(r[k]||0)));
for(let t=1;t<=6;t++)ROW.push(step(ROW.at(-1),2*t+1));
function edge(a,b){if(a===b)return false;if(a>b)return !edge(b,a);if(b<=0||a>=0)return true;
 const s=Math.max(-a,b);return !!ROW[s][s+a+b];}
function cyc([a,b,c]){return edge(a,b)===edge(b,c)&&edge(b,c)===edge(c,a);}
const u=ROW[4].slice(0,5),v=step(u,5);
if(u.join("")!=="11001"||v.join("")!=="11011"||String(step(v,5))!==String(u)||!cyc([-3,0,4]))throw Error("fixed triangle");
for(const [a,S] of [[-1,[-6,-3,6]],[-2,[-6,-3,6]],[-3,[-6,-5,5]],[-4,[-6,-5,3]]])
 if(!cyc(S)||!S.every(x=>edge(x,a)))throw Error("small triangle");
for(let t=0;t<=5;t++){
 const V=Array.from({length:2*t+1},(_,i)=>i-t),expected=[[1],[1,3],[1,3,4,5],[1,5,7],[1,5,9],[1,7,11]][t];
 let colors=V.map(()=>0),counts=[1];
 for(let i=1;i<expected.length;i++){
  const m=new Map();
  colors=V.map((a,j)=>{
   const q=Array(counts.at(-1)+1).fill(0);q[0]=colors[j];
   V.forEach((b,k)=>{if(edge(a,b))q[1+colors[k]]++});
   const x=q.join();if(!m.has(x))m.set(x,m.size);return m.get(x);
  }); counts.push(m.size);
 }
 if(String(counts)!==String(expected)||counts.at(-1)!==V.length)throw Error(["early rigidity",t,counts]);
}
```

Source-first neighbors: [affine peeling versus equal moments](https://github.com/eliottcassidy2000/abstract-structures/commit/98b695c0890795469d5dd5ad9ec719e78c12c8cd) suggests bypassing, not sharpening, the moment read, and [cyclic rim gluing](https://github.com/eliottcassidy2000/abstract-structures/commit/1b7bde408a8b2c5e92016c11ff876f3bdabc857d) keeps the named link instead of its aggregate. Three unrelated archive draws: [cyclic Fibonacci seam memory](https://github.com/eliottcassidy2000/math/commit/f0bb179f266ced795fdf500229b72a6eb9d4b2d6), [the Moore all-affected leakage obstruction](https://github.com/eliottcassidy2000/math/commit/b69ad8630e225ebb6e1801df2e43993dbcb2db5f), and [the signed local Ramanujan Gram certificate](https://github.com/eliottcassidy2000/math/commit/3afeb47403067104b174277a0989396a4052770f). The common tactic is to retain one witness that rules out an entire family, without asserting an implication between these problems.
