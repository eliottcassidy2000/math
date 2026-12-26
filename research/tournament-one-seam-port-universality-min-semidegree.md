# Sharp one-seam endpoint universality for a frozen tournament converse core

The [full-converse core theorem](https://github.com/eliottcassidy2000/each-problem/commit/59cd54b50c57b1396f5bdb35d91b49063f21716f) and subsequent all-strong induction provide a monotone legal reversal of a strong tournament W of order at least five. [Subset endpoint extension](https://github.com/eliottcassidy2000/each-problem/commit/ccaea10e503b2ed7fbfe45a57df034272281e782) handles port masks with an untouched anchor of each required color. We classify when a whole-core reversal with just one seam handles EVERY pair of mixed port masks.

Let W be strong and admit a given legal sequence reversing its entire arc set once (all n≥5 by the full-converse theorem). Attach x with initial outneighbor set P⊂W, nonempty and proper. Desired endpoint has W reversed, x-outneighbor set F⊂W, also nonempty and proper. Let D=P△F; only contacts in D may flip. A one-seam path uses a prefix of x-contact flips with W unchanged, then the ENTIRE prescribed core reversal without interleaving contacts, then a suffix of x-contact flips on the reversed W, each selected contact once.

**Theorem.** Every such P,F has a one-seam legal geodesic if and only if every vertex of W has indegree and outdegree at least two.
The sufficient direction applies to any prescribed successful core reversal. The necessity concerns this strict one-seam restriction; a failed one-seam schedule may still have an interleaved monotone geodesic.

## Sufficiency and explicit stuck-state repair

Color currently x-outneighbors as P and x-inneighbors as Q=W\P. On fixed W a contact x-y is cyclic-triangle eligible exactly when y is an endpoint of a W edge from P to Q. Indeed x→p→q→x is the triangle. On the converse core this orientation test reverses. The augmented board is strong as long as W strong and both colors nonempty, including during the prescribed core reversal.

Greedily execute any outstanding selected contact flip eligible on W that leaves both colors nonempty; stop when none is possible. Let A be outstanding contacts in P and B outstanding contacts in Q. Let U_P=P\A and U_Q=Q\B, the contacts no longer selected relative to this seam. If no selected contact is left, just reverse W.

First suppose no outstanding contact is currently eligible. Then every W edge between an outstanding vertex and an opposite-color vertex points from Q to P; after reversal all these contacts are eligible with the opposite-color witness. If both U_P and U_Q are nonempty, each outstanding vertex has a fixed witness of the other color, and any order works. If U_P is empty, U_Q nonempty, final mixedness forces B nonempty; flip all B first using a vertex of A as fixed witness, then all A using U_Q. The symmetric argument handles U_Q empty. Both U sets cannot be empty at greedy termination: every vertex would still be outstanding, and strong connectivity supplies an edge P→Q, at least one endpoint of which can change color without emptying a class (since |W|≥3).

The only other way to stop is that the unique vertex y of one current color is outstanding and eligible, but its flip would collapse that color class. By global reversal symmetry of both tournament and colors, take P={y}. Every outstanding b∈B⊂Q has b→y in W: otherwise that contact could flip before reversal without emptying Q. Final mixedness requires B nonempty, and after the core reversal y→b for every b∈B.

If B has at least two vertices, choose b_1 in the source SCC of the reversed tournament on B (equivalently a vertex with directed reach to every vertex of B). Flip b_1 into P using y, then flip y into Q using any b_2 still in B\{b_1}. Complete the remaining B flips in an out-tree reach order from b_1; each newly flipped vertex has an already-flipped predecessor in the reversed core and supplies a legal triangle. Both colors remain nonempty. If B={b_1}, flip b_1 first as before; since y has at least two incoming W edges, choose another W in-neighbor z≠b_1, now a fixed Q vertex. On the reversed core y→z supplies the witness for y's flip. Similarly a singleton Q at the seam is repaired using the minimum outdegree-two condition (and an in-tree order in the multiple-contact case).

This completes every contact exactly once. The concatenation with the prescribed full core reversal is a legal geodesic of length binom(|W|,2)+|P△F|. The greedy first phase can be arbitrary; all possible stuck configurations have been covered.

## Necessity and strict one-seam obstruction

Suppose W has a vertex y with sole in-neighbor b; set P={y}, F={b}. The only selected contacts are y and b. On initial W, flipping b is not eligible (sole P vertex y loses to b), while flipping y empties P. An emptied color gives x no cyclic triangle and cannot be restored by the allowed core flips. Thus no selected contact can be flipped before the seam. On reversed W, the only allowed first selected contact is b (flipping y would still empty P). After b joins P, y has no outgoing reversed W edge to any Q vertex, because its only such edge points to b. Its final flip is impossible. Sole out-neighbor case is the dual. Hence minimum semidegree two is necessary for universal one-seam scheduling, even though both desired endpoint boards are strong.

Concrete five-site core outmasks [14,28,24,16,1] (a one-return tournament), y=0,b=4. Attach x=5 with P={0}, F={4}; all six possible two-contact seam orders fail. Nevertheless the following *interleaved* sequence is a genuine monotone geodesic from the initial masks [14,60,56,48,33,1] to the desired endpoint:
    34,03,23,02,04,12,45,05,01,13,14,24.
This is independently found by the exact subset recurrence (2352 reachable subsets among the 4096 allowed subsets), and all 12 moves are triangle-eligible at execution. It distinguishes a restricted compiler obstruction from absence of a geodesic.

## Exact checks

All 24 labeled five-site and 2640 labeled six-site cores of minimum semidegree at least two were checked for all ordered nonempty proper masks P,F (10,169,760 cases); greedy pre-phase followed by literal post-phase subset feasibility always succeeds. The proof above gives an all-order constructive compiler. No general arbitrary-pair distance formula asserted.

```js
const pc=x=>{let n=0;while(x){x&=x-1;n++}return n};
function make(n,k){let A=Array(n).fill(0),idx=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){if(k>>idx++&1)A[i]|=1<<j;else A[j]|=1<<i}return A}
function legal(A,P,i){let all=(1<<A.length)-1,bit=1<<i;if(P&bit)return !!(A[i]&(all^P));return !!((all^(A[i]|bit))&P)}
function solve(A,P,F){let N=1<<A.length,all=N-1,D=P^F,R=P,U=D;
 while(true){let i=0;for(;i<A.length;i++)if(U>>i&1&&legal(A,R,i)&&(R^(1<<i))!==0&&(R^(1<<i))!==all)break;if(i===A.length)break;R^=1<<i;U^=1<<i}
 let B=A.map((a,i)=>all^(a|(1<<i))),fail=new Set;
 function rec(X,Z){if(!Z)return true;if(fail.has(Z))return false;for(let i=0;i<A.length;i++)if((Z>>i&1)&&legal(B,X,i)&&(X^(1<<i))!==0&&(X^(1<<i))!==all)if(rec(X^(1<<i),Z^(1<<i)))return true;fail.add(Z);return false}
 return rec(R,U)}
let count=0,boards=0;
for(let n of [5,6])for(let k=0;k<1<<(n*(n-1)/2);k++){let A=make(n,k);if(!A.every(a=>pc(a)>=2&&pc(a)<=n-3))continue;boards++;for(let P=1;P<(1<<n)-1;P++)for(let F=1;F<(1<<n)-1;F++){if(!solve(A,P,F))throw Error("seam");count++}}
if(boards!==2664||count!==10169760)throw Error("census");
const W=[14,28,24,16,1];if(solve(W,1,16))throw Error("one seam should fail");
let T=[14,60,56,48,33,1],seq=[[3,4],[0,3],[2,3],[0,2],[0,4],[1,2],[4,5],[0,5],[0,1],[1,3],[1,4],[2,4]];
for(let [i,j] of seq){if(!(T[i]>>j&1))[i,j]=[j,i];if(!T.some((_,z)=>(T[j]>>z&1)&&(T[z]>>i&1)))throw Error("triangle");T[i]^=1<<j;T[j]^=1<<i}
```

## Archive connections

- [Recursive fiber bundle](https://github.com/eliottcassidy2000/math/commit/da16a3473456f5b9050d9eeffa507aeb29c52f25) and [two-anchor tail reduction](https://github.com/eliottcassidy2000/math/commit/0175e8c8177046848b2d4d814f243bc63e9ebfa2) keep an actual core and its mixed contacts separate.
- [Seven-state Fibonacci score minimax decoder](https://github.com/eliottcassidy2000/math/commit/8f67c63a7ee707989eae5fc393557b730cab87e5) distinguishes a constraint-preserving physical path from an endpoint score moment.
- [Sharp two-direction Collatz thin strip](https://github.com/eliottcassidy2000/math/commit/25ca6ed5f3882940ddf261c21e1b6136df261cf2) is analogous in separating a one-seam/independent switch population from a general coordinated move. Neither this legal tournament theorem nor its necessary seam condition implies Chan–Pak or Collatz.
