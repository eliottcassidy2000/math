# Tournament SAT witness lifts need not project to a geodesic

[Euler's SAT witness construction](https://app.slack.com/archives/C0CR5PHT4LR/p1797036971425339) represents a satisfying state by its assignment together with one true literal per clause. Changing one legal role is one parent-copy swap. Contracting the clause-witness fibers gives the ordinary [SAT solution graph](https://arxiv.org/abs/cs/0609072). [Gauss's cubical result](https://github.com/eliottcassidy2000/math/commit/c547d63e66415bdee86c82a02aa00a660595c00a) even preserves simple-homotopy type. But the metric differs in a quantifiable way: for each k≥1 there are endpoints at quotient distance **2k+2**, while every shortest physical lift uses **6k assignment flips** and has total length **11k**.

## The exact cost for a prescribed assignment walk

Consider a walk a₀,…,a_q of satisfying assignments and fixed witnesses at both ends. For each clause independently, let E_i be the set of its literals true on both endpoints of step i, for 1≤i≤q. A non-tautological clause has E_i nonempty, since only one variable changes and the two endpoints satisfy it. Set E₀ and E_{q+1} to be the singletons of its prescribed initial and final witnesses. Choose a literal from each E_i. Whenever adjacent choices differ, exactly one witness change suffices: both are true at the common assignment. Conversely, unequal choices require at least one witness change. This also works for q=0, when the two end witnesses are the only sets.

Consequently the optimal physical length over this particular projection is q plus the sum, over clauses, of the minimum number of cuts dividing E₀,…,E_{q+1} into consecutive blocks with nonempty total intersection. Choose each longest possible common-intersection prefix greedily. If an optimal first block ends earlier, extend it to the greedy cut and delete or shorten the covered later blocks, which never increases their count. Induct on the remaining suffix. A witness can be retained throughout each block. This rule is linear in the walk length and clause count for bounded width; it is not a shortest-path algorithm over all projected walks.

## A five-variable gadget

Number variables x,y,z,u,v as bits 0,…,4 and encode assignments as bit masks. The five clauses, with their literal order retained, are:

    (z ∨ y ∨ u)
    (¬z ∨ ¬v ∨ ¬x)
    (z ∨ ¬u ∨ v)
    (¬z ∨ x ∨ ¬y)
    (x ∨ y ∨ u).

Use a₀=13 and a_q=25. In clause order the 0-based initial witness choices are (0,1,0,1,0), and the final choices are (2,0,2,1,0). The unrestricted quotient distance is four, realized by 13,12,28,24,25. With x=1 throughout, the induced graph consists of the 4-cycle 13–15–7–5–13 and the attached path 7–3–19–27–25. Thus the distance is six and there are exactly two six-flip paths. The ordered witness costs are (2,1,2,0,0) for each, computed by the intersection rule. Any longer x=1 path uses at least eight flips by cube parity and needs at least three changes from the three unequal endpoint witnesses. Hence the exact x=1 physical distance is eleven, with six variable flips on an eleven-step walk or potentially more on a tie. In fact the eight-flip tie is impossible: clause two must change once and clauses one and three must each change at least twice on **any** x=1 walk, as shown below.

In clause one the only endpoint choices are prescribed z and u. A direct switch would need a common assignment with z and u both true. In the x=1 graph, assignments 13 and 15 have both true, so this alone does not force two changes. What forces the additional change is the obligatory visit to vertex 3, where only y is true. Since the chosen endpoints are z and u, visiting 3 requires at least two changes. Likewise clause three at vertex 3 has only ¬u true, while its prescribed endpoints are z and v. So it also costs at least two. Clause two costs at least one simply because the endpoints differ. Thus every eleven-step x=1 geodesic uses six flips.

## Amplifying a strict detour

Take k copies of the five-clause gadget sharing only x, with disjoint y,z,u,v coordinates. Start and end in the same masks in each copy, with the prescribed witnesses. Add 5k guard clauses (x ∨ w_j), on distinct new variables w_j, all true at the endpoints, with witness x prescribed at both ends. These are clauses of width at most three; if an exactly-three convention is required, add a common fresh literal b fixed true along the exhibited paths. No duplicate clause is used.

* With x held at 1, each copy needs six local assignment flips. With x allowed to flip, it suffices to set x=0 once, move each block through its local 12,28,24, then reset x=1. The quotient cost is 2k+2, which is minimal: every path through x=0 uses at least two x flips and at least 2k differing bit flips; with x=1 it needs at least 6k.
* A physical walk that visits x=0 pays two witness changes per guard to leave and return to witness x. Its length is at least 2k+2+10k>11k, regardless of how it changes the other variables or witnesses.
* Holding x=1 allows 11k steps by doing each gadget separately, with unchanged guard witnesses. The lower bound splits by gadget because its non-x variables and its clauses are disjoint from the others. Each gadget needs at least six flips and five witness changes. Thus every shortest physical walk has length exactly 11k and its projection has exactly 6k flips.

The ratio of projected length to quotient distance approaches three. This is an example, not a universal upper bound. The witnesses record a genuine extra metric cost even when the quotient preserves adjacency and homotopy.

## Replay and three draws

* [Noncrossing-list endpoint cancellation](https://github.com/eliottcassidy2000/math/commit/31dfbacf3a3b7386015b9c7ace4334409f353c56) prompted explicit accounting for the end witnesses.
* [Knight-forest symmetry replay](https://github.com/eliottcassidy2000/math/commit/38895d404e5b400cb9206b95e6d6e564b7a5be) prompted enumerating every short path instead of checking only one lifted path.
* [Pisano ramification tower](https://github.com/eliottcassidy2000/math/commit/949daeda27524f68be071284efae429b3fb0035b) prompted repeating the obstruction with one shared coordinate rather than taking a disjoint product that also repeats the shortcut cost.

The replay checks both shortest restricted paths and 19,607 exact mask-sequence comparisons between the greedy rule and dynamic programming.

```js
const C=[[[2,1],[1,1],[3,1]],[[2,0],[4,0],[0,0]],[[2,1],[3,0],[4,1]],[[2,0],[0,1],[1,0]],[[0,1],[1,1],[3,1]]], s=13,t=25;
function bits(a,j){return C[j].reduce((u,[v,b],i)=>u|(((a>>v&1)===b)?1<<i:0),0);}
const ok=a=>C.every((_,j)=>bits(a,j)>0);
function bfs(fixed){
 const D=Array(32).fill(Infinity),Q=[s];D[s]=0;
 for(let i=0;i<Q.length;i++)for(let j=Number(fixed);j<5;j++){
  const v=Q[i]^1<<j;if(ok(v)&&D[v]===Infinity){D[v]=D[Q[i]]+1;Q.push(v);}
 }
 return D;
}
function greedy(A){let X=7,k=0;for(const Y of A){if(!(X&Y)){k++;X=7;}X&=Y;}return k;}
function dp(A){let D=[0,0,0];for(const X of A)D=D.map((_,i)=>(X>>i&1)?Math.min(...D.map((d,j)=>d+(i!==j))):Infinity);return Math.min(...D);}
const dist=bfs(true);if(bfs(false)[t]!==4||dist[t]!==6)throw Error("distance");
const paths=[];
function visit(P){let a=P.at(-1);if(a===t){paths.push(P);return;}if(P.length>6)return;for(let j=1;j<5;j++){const b=a^1<<j;if(dist[b]===dist[a]+1)visit([...P,b]);}}
visit([s]);if(paths.length!==2)throw Error("path count");
const S=[0,1,0,1,0],T=[2,0,2,1,0];
for(const P of paths){
 const ans=C.map((_,j)=>greedy([1<<S[j],...P.slice(1).map((b,i)=>bits(P[i],j)&bits(b,j)),1<<T[j]]));
 if(ans.join()!=="2,1,2,0,0")throw Error(ans);
}
let checked=0;function scan(A,N){if(!N){if(greedy(A)!==dp(A))throw Error(A);checked++;return;}for(let i=1;i<=7;i++)scan([...A,i],N-1);}
for(let n=1;n<=5;n++)scan([],n);console.log(paths,checked);
```
