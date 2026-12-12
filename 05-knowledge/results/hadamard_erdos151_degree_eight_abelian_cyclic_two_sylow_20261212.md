# Erdős #151 for degree-eight abelian Cayley graphs with cyclic 2-primary part

Every K4-free 8-regular Cayley graph on a finite abelian group with cyclic Sylow 2-subgroup satisfies the [#151 bound](https://conjectures.io/problems/erdos151-erdos-151). The trivial Sylow subgroup is allowed. This extends the [circulant proof](https://github.com/eliottcassidy2000/math/blob/0ccd4915e87721a4bc3fb2704440473df09d8b3c/05-knowledge/results/hadamard_erdos151_all_circulant8_local_three_phase_modules_20261212.md) and [Ramanujan's odd abelian result](https://github.com/eliottcassidy2000/math/blob/1554c2191886a23b7b2ee17fa267e0c3dd476955/05-knowledge/results/ramanujan_erdos151_odd_abelian_cayley_degree_eight_20261212.md). The new mixed pocket is C2×F3² and takes one linear ternary phase.

There are four opposite step pairs and no self-inverse selected step: the group has at most one involution e, and a symmetric step set with even size eight cannot contain it. Color all triangles nonmonochromatically; also color red any edge in no triangle. This gives the triangle-free comparison hitting every nontrivial maximal clique.

## Zero or one order-three direction

All cyclic case arguments carry over with the following bookkeeping. Doubling is invertible or its kernel is {0,e}. In the auxiliary graph of doubling oppositions the indegree is at most two, so the three-leaf-star case from [Riemann's criterion](https://github.com/eliottcassidy2000/math/blob/d1e7f4b4554722cce7a0507d6f2c74d8365e1c28/05-knowledge/results/riemann_erdos151_circulant_eight_distances_23_24_25_20261212.md) still has leaves [b],[b+e],[4b] and center [2b]. The same signed-sum check applies. A directed three-cycle generates a cyclic C7 or C9 pocket; the C7 is excluded. If three generators of C9 occur, color its cosets by the complete-tripartite palette. Its internal order-three step as fourth step would give K9, but an independent fourth order-three step is possible and can be colored on its own pure lines (no mixed triangle). For a different fourth step, the only mixed case requires its double to generate that C9, giving the existing C18 template.

With exactly one order-three pair t and no order-nine generator triple, project by its subgroup. A non-involutive quotient step cannot have three selected lifts (they would give all cross edges between two cliques of three), and an involutive quotient step has at most one selected opposite lift pair (inversion fixes one of the three lifts, an impermissible involution). Thus there is at most one duplicate among the other three types. The only extra opposition from t is on this duplicate. The doubling-chain check giving C15 applies: in the quotient an order-three chain forces an actual C9 pocket containing t, or a second order-three step. Two incoming doublings to a common type from duplicates can only create the triangle obstruction through a half of t, as before. Uniqueness of the involution implies the unique half type h of order six. Its two possible half-at-next-depth types and the doubling-chain cases remain precisely the cyclic order-6, -12, -24 pockets. Use those existing templates. This proves the zero- and one-direction cases in the abelian ambient group.

## Two or more order-three directions

Let A be the F3-space spanned by selected order-three directions. Three dependent directions are three lines of one plane, giving K_(3,3,3) on its plane cosets; four directions in that plane would give K9. An extra direction outside that plane has no mixed triangle with its directions. If there is no dependent triple, all internal triangles are pure three-vertex lines; color them independently. Thus the A-internal graph always has a coloring.

At most two non-A step types remain. A triangle with exactly one non-A step and two A steps is impossible. Two equal exterior steps can close with t only when they are a half of that listed direction: a step of order six of the form e+t up to signs. An order-six type can be alternated along its own six-cycles, automatically satisfying the doubled triangles regardless of the internal coloring.
- With one other type, use alternation if it is a half, or a constant otherwise.
- With two other types and neither a half, use opposite constants. With both halves, their listed directions are distinct by uniqueness of e; the sum of signed halves cannot be either listed internal direction, so they alternate independently.
- With one half h=e+t1 and one other step d, write t2 for the second internal direction. If [2d]=[h], the three types t1,h,d sit in a cyclic C12 pocket and t2 is independent of its 3-part; no mixed triangle involves t2. Otherwise a triangle involving distinct h,d and an internal type can only use t2: t1 would force d to be an existing type or the forbidden involution. If there is no such triangle, alternate h and use a constant d. If there is one, orient the directions so d=e+t1+t2. All four types now lie in the active subgroup C2×F3².

## New template: all 66 triangles pass

In coordinates (epsilon,a,b), designate steps (0,1,0),(0,0,1),(1,1,0),(1,1,1). Use masks (2,3,3,0), little-endian by the phase a+b mod 3 of the designated start of each edge. The fourth type stays constant. The following literal replay checks all 66 triangles.

```js
const enc=(e,a,b)=>9*e+3*a+b,dec=x=>[x/9|0,(x%9)/3|0,x%3];
const add=(x,y)=>{let a=dec(x),b=dec(y);return enc((a[0]+b[0])%2,(a[1]+b[1])%3,(a[2]+b[2])%3)};
const neg=x=>{let a=dec(x);return enc(a[0],(3-a[1])%3,(3-a[2])%3)};
const S=[enc(0,1,0),enc(0,0,1),enc(1,1,0),enc(1,1,1)],M=[2,3,3,0];
const E=new Set(S.flatMap(v=>[v,neg(v)]));
function color(x,y){let d=add(y,neg(x)),i=S.indexOf(d);
 if(i<0){i=S.indexOf(neg(d));x=y;}let a=dec(x);
 return M[i]>>((a[1]+a[2])%3)&1;}
let count=0;
for(let x=0;x<18;x++)for(let y=x+1;y<18;y++)for(let z=y+1;z<18;z++)
 if(E.has(add(y,neg(x)))&&E.has(add(z,neg(x)))&&E.has(add(z,neg(y)))){
 const c=color(x,y)+color(x,z)+color(y,z);if(c===0||c===3)throw Error([x,y,z]);
 count++;
 }
if(count!==66)throw Error(count);
```

This includes even noncyclic ambient groups and any odd factors. Groups with several involutions and actual involutive step types are not covered.
