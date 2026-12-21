# Corrected bounds on the first nonabelian depth-nine model

For the marked nonhalting triangular clock at relation depth nine, the least order of a finite model with *noncommuting translation conjugates* lies in **[960,2808]**. An earlier revision miscounted the attaining group by a factor of three. This is distinct from the unrestricted minimum 432, which has commuting conjugates. The argument continues [Shannon's six-conjugate reduction](https://github.com/eliottcassidy2000/math/blob/59dc21f5de45bc7f9f93c772bb7bb56844f6f796/research/shannon-triangular-depth-eight-nine-unrestricted-centralizer-proof.md), [the eight-conjugate test](https://github.com/eliottcassidy2000/math/blob/main/research/triangular-depth-nine-nonabelian-order-at-least-576.md), and [the square-clock bound 864](https://github.com/eliottcassidy2000/math/blob/main/research/triangular-depth-nine-nonabelian-order-at-least-864.md).

## Lower bound: there is no model below 960

Use the same conjugacy class graph (edges mean noncommuting), and centralizer C of a. For at least ten conjugates the square-clock argument gives |C|≥96, hence order ≥960. Seven and eight are excluded as before (the viable eight-vertex graph requires order ≥1152). In the range at issue the only cases to check are six and nine.

**Six conjugates:** the image is the two-triangle group of order 72. The only remaining order below 936 is 864, with kernel K of order 12, and a²∈K has order six or twelve. For order twelve, K is cyclic and its unit multipliers square to one, forcing a₂²=a² in length eight. For order six, if a₁² generates the same cyclic subgroup, b preserves it and its two multipliers force a short identity. Otherwise the commuting squares generate all of K≅C₃×C₂². Each a_i centralizes K: it centralizes the unique C₃ by its own fourth power, and its own involution a_i⁶ and the neighboring one a_(i+1)⁶ are distinct and span C₂². Hence the translation subgroup centralizes K. In its image S₃×S₃, a₀ and a₂ are transpositions in the same factor and conjugate. Lifts that differ by K have the same square modulo K². This says their square's 2-primary parts agree, and their 3-primary parts agree too because the square of b acts trivially on C₃. Thus a₂²=a² gives the forbidden length-eight identity in this case as well.

**Nine conjugates:** there are the six marked addresses and three outside them. The outside part is either moved by a 3-cycle or has a b-fixed vertex. If fixed and adjacent to the marked six, the graph must have degree six: all outside vertices attach to all marked vertices and form an independent triple. They are twins, whereas the original six are not, contradicting vertex transitivity. If fixed and not attached, degrees are at most two, and no outside vertex can attach to the marked six (a swapped outside pair would have orbit size three on the marked six under b²). The graph is then three triangles.

If the outside vertices form a b-cycle of length three, let e be the number of outside neighbors per original vertex, d the degree on the original six, and ε the outside subgraph degree (0 or 2). Regularity gives d=e+ε. The only possibilities are:
- e=1,d=1 or e=0,d=2: three triangles. In the first case the opposite matched pair has the same outside neighbor because b³ fixes the outside vertices.
- e=2,d=2: not transitive. A marked vertex's neighborhood has three edges (a path of length three), whereas an outside vertex's neighborhood has two disjoint edges.
- e=3,d=3: the outside twins again violate transitivity.
- e=1,d=3: the 3×3 rook graph. Its automorphisms preserve or exchange the two classes of maximum cliques (rows and columns), so a nonidentity fixes at most three vertices. The conjugation action of any vertex would have degree four, hence fix five vertices. Impossible.

In three triangles the conjugation image contains S₃³, since each acting vertex transposes the other two members of its own component and fixes both other components. This already has order 216; the kernel contains a² of order at least five. So this case needs at least 1080 elements. This closes the entire lower range.

## A 2808-element model

Use
```
G = (C₁₃ × S₃ × S₃) ⋊ C₆.
```
The marked b acts by (z,f,g)↦(3z,RgR^(-1),f), where R=(012), and a=(1,(01),1). The action has order six, a² generates C₁₃, and the six conjugates project onto both S₃ factors, so the two marks generate G and the translations are nonabelian. To verify relation depth nine, run breadth-first in the joint state consisting of b-phase, the actual clock's translation (d,x+yζ), and the model's translation (z,f,g). At phase zero the tests agree on every state reached. The full replay visits 13,779 states:

```js
const P=[];for(let a=0;a<3;a++)for(let b=0;b<3;b++)if(a!==b)P.push([a,b,3-a-b]);
const pi=a=>P.findIndex(p=>p.every((x,i)=>x===a[i]));
const I=pi([0,1,2]),T=pi([1,0,2]),R=pi([1,2,0]),ri=pi([2,0,1]),m=(x,y)=>pi(P[y].map(j=>P[x][j]));
const E=[[1,0],[0,1],[-1,-1]],U=[[1,T,I]];
for(let j=1;j<6;j++){const [z,f,g]=U.at(-1);U.push([z*3%13,m(m(R,g),ri),f])}
const st=[[0,0,0,0,0,I,I,0]],seen=new Set(["0,0,0,0,0,0,0"]);
for(let i=0;i<st.length;i++){
 const [j,d,x,y,z,f,g,L]=st[i];
 if(!j&&((!d&&!x&&!y)!==(!z&&f===I&&g===I)))throw Error("bad short word");
 if(L===9)continue;
 const [u,v]=E[j%3],sg=j%2?-1:1,[a,p,q]=U[j];
 for(const r of [[(j+1)%6,d,x,y,z,f,g],[(j+5)%6,d,x,y,z,f,g],[j,d+sg,x+u,y+v,(z+a)%13,m(f,p),m(g,q)],[j,d-sg,x-u,y-v,(z+13-a)%13,m(f,p),m(g,q)]]){
  const key=r.join();if(!seen.has(key)){seen.add(key);st.push([...r,L+1]);}
 }
}
if(st.length!==13779)throw Error("state count");
```

The neighboring diamond initially prices the centralizer; the two new outside addresses lead to the prism neighborhood test and the three-address extension to the rook test. The attainable example uses a *single* shared cyclic register attached to two symmetric triangle shores, not a product of separate commutator witnesses. The result prices a finite local model and does not encode halting into a new ordinary automorphism tower.
