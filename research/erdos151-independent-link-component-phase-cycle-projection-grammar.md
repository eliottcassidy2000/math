# Independent link-component phases: exact three-port cycle grammar

2026-12-22. Refines [Hardy's complementary-phase network XOR test](https://github.com/eliottcassidy2000/math/commit/5339262d8f03a9b866470d51f009950e59c9d61e) and [Euclid's signed graph compatibility](https://github.com/eliottcassidy2000/math/commit/1718acf14849f4c2da7456fc7117e3b4e15b347b). Work on a triangle-free center set S whose exterior links are bipartite. Retain independent proper-color complement phases for every CONNECTED exterior-link component of each center, rather than one phase for the entire center. This ensures each exterior triangle with one center is legal for any frozen edge colors. Assume each center-center edge has exactly three common exterior sites (the basic three-port case).

Make a factor graph: variable vertices are those independent component phases, constraint vertices the center-center edges, and a factor connects every phase appearing in its two port words. Unused phases can be omitted. A factor is legal iff the named pair of port words x,y does not have both a shared 00 position and a shared 11 position. This is the exact condition for choosing a bit on that physical edge; since centers are triangle-free edges can then be colored independently.

## Exact two-variable projections on a three-port factor
Given a factor and two selected component phases, project its legal relation onto those phases, allowing all other phases to vary. The relation is always full, equality, or inequality. There is no empty projection: every three-position pair is compatible for at least one of a common endpoint's two complementary phases, and global simultaneous complement gives full unary marginals.

If both selected variables live on the same endpoint, the projection is FULL: fix them, fill that endpoint arbitrarily, then use a whole complementary pair at the other endpoint. If either endpoint has three independent marked components, the projection is also FULL: with at most one fixed phase there, choose that entire port constant.

For opposite-endpoint selected variables all remaining cases are as follows. A one-component port has a fixed word up to its chosen phase, and a 2+1 port has a two-site component P and a singleton. Call P split if the two base bits are opposite, independent of phase. If a 2+1 port's pair is NOT split, its two components can always make the entire word constant while respecting the selected phase, hence projection full. A constant one-component port is likewise always free.

For the remaining cases, write M(x) for majority and D(x) for the minority address of a mixed triple. Two mixed port words are compatible iff M(x)⊕M(y)=[D(x)=D(y)].
1. Two one-component mixed ports: the ordinary rigid XOR from the prior result.
2. One-component x versus 2+1 y with split P:
   - selected singleton phase on y: M(y) fixed, D(y) can be either element of P. Projection rigid precisely when D(x) is the singleton address (outside P), forcing M(x)=M(y).
   - selected pair phase on y: its two toggled bits are fixed while the singleton is free. Projection rigid precisely when D(x) is in P, forcing y_(D(x))=M(x).
3. Two 2+1 split ports: projection rigid iff BOTH selected variables are the pair phases AND the two pairs have IDENTICAL named support. It then requires opposite actual ordered assignments on their shared pair. Every other case is full.

Proof of the last case: with fixed singleton, majority is fixed and either pair address can be the minority. With fixed pair, the minority can be either address and majority is the value at the other. If both singleton phases fixed, any two two-element address sets intersect and admit a choice of distinct addresses, so both required parities can be attained. If one singleton and one pair phase fixed, choose the pair-side minority in the overlap and the singleton-fixed side can choose equality or inequality. If both pairs fixed but supports differ, choose the first minority outside the other support and adjust the second minority to give the same majority; addresses necessarily differ. If supports agree, equality of minority addresses or swapping them gives compatibility exactly when the two pair words are opposite. This proves every case and all signs. Exact exhaustive replay over all 5 labeled partitions on each endpoint, all frozen 3-bit words, all selected phase choices, and all independent phase assignments confirms the table (6,400 projections; code below counts them precisely).

## Global pseudo-forest theorem
Suppose the factor incidence graph is a pseudoforest (each connected component contains at most one cycle). Delete leaf branches by existentially eliminating variables and factors. Every tree branch imposes NO unary restriction: by induction factors have nonempty globally complement-invariant relations, so both values of the attachment phase extend. In a cyclic component, project each factor onto its two variables on the unique incidence cycle. The projection table above is exact because all off-cycle branches have full unary marginals and are disjoint. Hence the entire phase network is feasible iff every incidence cycle contains a FULL projected factor or its rigid XOR labels sum to zero. Any tree component always extends. Recover actual component phases by choosing a cycle assignment then reconstructing branches.

The same proof works for cactus incidence graphs if no two simple cycles share a factor vertex (they may share a variable): the block-cut tree messages are still full unary when the individual cycle is satisfiable. Thus independent component flips remove many odd whole-center cycles, even if the physical center graph itself has chords. A remaining odd obstruction in this class must cross every factor between opposite endpoints, have no port with three components, and at 2+1/2+1 transitions the cycle must use split pair phases with the SAME named address pair. This is a concrete marked holonomy obstruction rather than an assumption that every rail is rigid.

The theorem covers a specific factor-graph class and triangle-free center set, not arbitrary Erdős #151. Extra all-center triangles or factor cycles sharing a constraint require keeping their joint relation.

## Executable exhaustive local replay
```js
let parts=[[0,0,0],[0,0,1],[0,1,0],[0,1,1],[0,1,2]],checks=0;
let compatible=(x,y)=>(x&y)===0||((~x&~y)&7)===0;
let pop=x=>x.toString(2).replaceAll("0","").length;
let low=x=>[1,2,4].indexOf(x);
function decode(x,p,s){return p.reduce((z,c,i)=>z|(((x>>i&1)^(s>>c&1))<<i),0)}
function count(p){return Math.max(...p)+1}
function pair(p){let n=count(p);if(n!==2)return [];return [0,1,2].filter(i=>p.filter(x=>x===p[i]).length===2)}
for(let p of parts)for(let q of parts)
for(let a=0;a<count(p);a++)for(let b=0;b<count(q);b++)
for(let x=0;x<8;x++)for(let y=0;y<8;y++){
 let projected=0;
 for(let s=0;s<1<<count(p);s++)for(let t=0;t<1<<count(q);t++)
   if(compatible(decode(x,p,s),decode(y,q,t)))projected|=1<<((s>>a&1)+2*(t>>b&1));
 let np=count(p),nq=count(q),P=pair(p),Q=pair(q),rigid=false;
 function active(w,r,R){return count(r)===1 ? (w!==0&&w!==7):count(r)===2&&((w>>R[0]&1)!==(w>>R[1]&1))}
 if(active(x,p,P)&&active(y,q,Q)){
   if(np===1&&nq===1)rigid=true;
   if(np===1&&nq===2){let D=low(pop(x)===1?x:x^7);rigid=(Q.includes(D)===(q[Q[0]]===b))}
   if(np===2&&nq===1){let D=low(pop(y)===1?y:y^7);rigid=(P.includes(D)===(p[P[0]]===a))}
   if(np===2&&nq===2)rigid=p[P[0]]===a&&q[Q[0]]===b&&String(P)===String(Q);
 }
 if(rigid!==[6,9].includes(projected)||(!rigid&&projected!==15))throw Error("projection");
 checks++;
}
if(checks!==6400)throw Error("count "+checks);
```
The 6400 projection count comes from 64 base-word pairs times (1+2+2+2+3)^2 phase choices. The larger loop of underlying phase extensions is not counted as distinct projections.
