# Three symbols suffice and are necessary for the fourth Pell relay report

**Exact result.** On a fixed branch and the preceding coarse anchor cell, the three folded primes and the first unfolded prime can correct one wrong report. The unfolded prime need only send **one ternary symbol**, a fixed predicate of its raw seed address. A binary symbol cannot replace it, even if that last predicate is selected after seeing the first three reports. This holds at the 37,643 digit and at the next digit, 3,162,011.

| Target prime p | First three raw reports | Final ternary report | Reflection sums mod p |
| --- | --- | --- | --- |
| 37643 | 225859, 752861, 2032721 | 3162011 | 30179, 16529, 13093 |
| 3162011 | 6324023, 31620109, 82212287 | 94860329 | 275250, 887148, 1175883 |

The calibrated first row is from the [37643 one-lie readout](https://github.com/eliottcassidy2000/math/blob/4b7960ec5b13ed2c38f1be8e7f682a1c62854781/research/collatz-pell-37643-digit-one-lie-distinct-prime-budget.md). For the second row use the [verified phase-and-order scan](https://github.com/eliottcassidy2000/math/blob/589b9b2f316029b6863e9fceda67c7625c24c986/research/collatz-pell-94860329-relays-first-3162011-digit.md); all three lower reflection pairs are realized on either permitted branch with the old anchors fixed. Use the exponent e modulo p as the digit coordinate, which differs from the physical first fine digit by a known affine bijection. The final prime's raw address determines e modulo p on each indicated cell.

## How to encode one ternary symbol

Join (x\ne y) when (x+y) is one of the three reflection sums (a,b,c\pmod p). Two distinct digits agree on at most one raw report. To make the four-coordinate distance at least three, it is both necessary and sufficient that digits adjacent in this graph have different final symbols. Given a corrupted transcript, retain the unique digit supported by at least three reports, interpreting the final symbol as a set of allowed digits.

The graph is connected: two different reflections compose to a nonzero translation of the prime cycle. Root a spanning tree at (a/2), where the first reflection has no edge, so the root has degree two. Color in reverse tree order; each nonroot vertex has one still uncolored neighbor, and the root itself has at most two neighbors. Three colors always suffice. The final sensor can compute a fixed color of its raw residue via the unfolded inverse; the decoder need not see that residue.

## A binary last report fails even with feedback

There is a triangle at (((a+c-b)/2,(a+b-c)/2,(b+c-a)/2)). In each of the first three queries report the common raw address of the corresponding triangle edge. Each of the three candidate digits agrees with two reports and can have spent its sole lie on the remaining report. Realize the edge equalities at a common frozen admissible nuisance phase in the calibrated board, and choose large representatives to preserve both actual joins. Thus all three candidates remain possible and the final report must distinguish them honestly. Its required alphabet size is at least three even if the decoder selects its final predicate after this transcript. A binary predicate cannot certify the digit here. This is not a claim about arbitrary interleaving of compressed and raw queries.

The next relay therefore does have the same distance as the earlier one, even with the last output compressed. This refines the [one-bit noiseless repair](https://github.com/eliottcassidy2000/math/blob/51093266abdd79e1690ee2f5f4cca09f1e1e8e3f/research/collatz-pell-two-folded-relays-one-bit-repair.md): a *triangle of three lies already spent* replaces the two-reflection path.

## Exact census of one deterministic coloring

The replay reproduces three nonempty color classes and checks every edge, including all 3,162,011 phases at the second link. The class sizes are not optimization claims.

```js
function color(p,C){
 const m=x=>((x%p)+p)%p,half=x=>{x=m(x);return (x+(x%2)*p)/2;},root=half(C[0]);
 const a=new Uint32Array(p),seen=new Uint8Array(p);let n=1;a[0]=root;seen[root]=1;
 for(let i=0;i<n;i++)for(let c of C){const y=m(c-a[i]);if(!seen[y]){seen[y]=1;a[n++]=y;}}
 if(n!==p)throw Error("graph disconnected");const board=new Uint8Array(p),count=[0,0,0];
 for(let i=p-1;i>=0;i--){let x=a[i],mask=0;for(let c of C){const y=m(c-x);if(board[y])mask|=1<<board[y];}
 let z=1;while(mask&(1<<z))z++;if(z>3)throw Error("fourth symbol");board[x]=z;count[z-1]++;}
 for(let x=0;x<p;x++)for(let c of C){const y=m(c-x);if(y!==x&&board[x]===board[y])throw Error("missed fold");}
 const T=[half(C[0]+C[2]-C[1]),half(C[0]+C[1]-C[2]),half(C[1]+C[2]-C[0])];
 if(new Set(T).size!==3||new Set(T.map(x=>board[x])).size!==3)throw Error("triangle");
 return {root,count,T};
}

const A=color(37643,[30179,16529,13093]),B=color(3162011,[275250,887148,1175883]);
if(A.count.join()!=="18622,18699,322"||A.T.join()!=="32193,35629,18543")throw Error("first board");
if(B.count.join()!=="1578941,1579448,3622"||B.T.join()!=="1862998,1574263,2474896")throw Error("next board");
```

Archive transfers: the [distribution audit](https://github.com/eliottcassidy2000/math/blob/2ea0220b4d248e855358a60af07ecea3489bceb8/session208/core-improved/REVIEW.md) supplies the rooted traversal as a verifiable certificate; the [tournament triple decoder](https://github.com/eliottcassidy2000/math/blob/0d0c1d2dbef46f48385bc0c46258ca547565e24b/05-knowledge/results/tournament_entropy_triple_decoder_20261202/README.md) motivates keeping a named triangle rather than aggregate pair counts; the [Smith defect clock](https://github.com/eliottcassidy2000/math/blob/a0d56c5607ce0fe302f6ffdbf00736310b995c67/05-knowledge/results/affine_smith_binary_balanced_word_exact_defect_optimizer_20261210.md) cautions against identifying color frequencies with optimal cost. The arithmetic scope is the fixed Pell family and not a descent proof.
