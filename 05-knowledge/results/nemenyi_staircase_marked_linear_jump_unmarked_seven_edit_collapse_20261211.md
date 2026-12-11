# A linear staircase flip collapses to seven edits when the spine is forgotten

**Proved.** The two tournaments in [Littlewood's odd-cycle three-margin fiber](https://github.com/eliottcassidy2000/math/commit/68a1cfc8d4caa21147706c9f0700cdaf9ac7c12c) are distinct even after identifying converses. But after relabeling they differ in **at most seven arcs**, at every order N≥10 (including terminal zero-margin padding at odd orders). They also share an induced subtournament on N−3 vertices. Thus the exact linear jump in the marked fiber gives no linear lower bound in unmarked arc-edit distance. This proves an upper bound of seven, not that seven is the optimal unmarked distance.

## Use the actual endpoint columns, not just line-sum labels

For even order set N=2k+6, k≥2. A cell (i,j) in the staircase reverses the arc i→i+j+2 relative to the transitive baseline. The marked Hamilton spine is untouched. Let P use the directed polygon

    0,1,2k,3,2k−2,…,2k−1,2,0

as cells and Q its transpose. The high two diagonal sums are 2k+1 and 2k+3, so both high families of changed arcs end at just two vertices, A=N−3 and B=N−1. The only low upper endpoints are 3 and 4. Write C=N−2, between the two high endpoints.

For every active lower endpoint i from 3 through 2k, its two polygon neighbors correspond to the two distinct high sums. Thus P and Q reverse exactly opposite choices of i→A and i→B. On the first three lower endpoints, the reversed targets are

    lower i          0   1   2
    P reverses       3   A   4
    Q reverses       4   3   A.

Read Q after the permutation `π=(0 1 2)(A B)` (so at index i read the Q label π(i)). Swapping A and B matches both high-endpoint choices for every active i≥3. The rotation of the first three vertices makes their low flips agree, leaving only the disagreement A versus B for i=1. These changes also reverse the transitive baseline on two arcs within {0,1,2} and on all three arcs within {A,C,B}. More explicitly the entire discrepancy set is

    {02, 12, 1A, 1B, AC, AB, CB}.

No other ends are moved, and the early and late blocks each retain their order relative to every vertex outside the block. Deleting {2,A,B} covers all seven discrepancies, proving the induced-subtournament assertion. Appending one zero-margin terminal site adds a common sink, unchanged by this relabeling, so the comparison holds at the padded odds as well.

## The quotient does not identify the two endpoints

They have exactly the same labeled scores: reversing a cell subtracts one from its row score and adds one at its upper-endpoint diagonal, and both margins coincide. In particular vertices 0 and 4 have respective scores N−2 and N−5, each unique in the degree sequence. To see uniqueness, the first five scores are N−2,N−3,N−4,N−4,N−5; other ordinary vertices have smaller degree, and A and B have degrees k+2 and k−1, smaller than N−5. Yet arc 04 is reversed in exactly one board. Therefore no isomorphism can identify the endpoints.

An isomorphism with the converse would require the score multiset to equal its complement under d↦N−1−d. For k≥3, degree 5 occurs at the ordinary vertex 2k−1, while N−6 does not occur. At k=2 the multiplicities of scores 1 and N−2 differ. This excludes converse isomorphism in the even case; in the padded case both tournaments have a sink but no source, which excludes it immediately. Consequently the marked jump is linear between two distinct merged classes whose unmarked edit distance stays in [1,7]. The argument concerns the base odd-cycle seed; no claim is made about the additional translated block constructions with extra directions.

## Replay

Check the seven-arc certificate, equal labeled scores, the unique-degree witness, absence of converse identification, and the three-deletion certificate at 95 even orders (651,700 arc comparisons).

```js
function seed(k){const q=[0];for(let r=0;r<k;r++)q.push(2*r+1,2*(k-r));const P=q.map((v,i)=>[v,q[(i+1)%q.length]]);return [P,P.map(([i,j])=>[j,i])];}
function board(k,rev){const N=2*k+6,T=Array.from({length:N},(_,i)=>Array.from({length:N},(_,j)=>i<j));for(const [i,j] of seed(k)[rev]){const b=i+j+2;T[i][b]=false;T[b][i]=true;}return T}
function dis(P,Q,pi){let d=[];for(let i=0;i<P.length;i++)for(let j=i+1;j<P.length;j++)if(P[i][j]!==Q[pi[i]][pi[j]])d.push([i,j]);return d}
let kcount=0,arcs=0;
for(let k=2;k<=96;k++){
 const P=board(k,0),Q=board(k,1),N=P.length,A=N-3,B=N-1,C=N-2;
 const pi=P.map((_,i)=>i);[pi[0],pi[1],pi[2]]=[1,2,0];[pi[A],pi[B]]=[B,A];
 const diff=dis(P,Q,pi),want=[[0,2],[1,2],[1,A],[1,B],[A,C],[A,B],[C,B]];
 if(JSON.stringify(diff)!==JSON.stringify(want))throw Error([k,diff]);
 const D=P.map(r=>r.filter(Boolean).length),E=Q.map(r=>r.filter(Boolean).length);
 if(D.join()!=E.join()||D.filter(x=>x===D[0]).length!==1||D.filter(x=>x===D[4]).length!==1||P[0][4]===Q[0][4])throw Error("marked score witness");
 const sort=x=>x.slice().sort((a,b)=>a-b).join();
 if(sort(D)===sort(D.map(x=>N-1-x)))throw Error("converse");
 if(diff.some(([u,v])=>![2,A,B].includes(u)&&![2,A,B].includes(v)))throw Error("deletion");
 kcount++;arcs+=N*(N-1)/2;
}
console.log({kcount,arcs});
```
