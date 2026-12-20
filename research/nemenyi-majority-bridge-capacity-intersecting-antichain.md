# Majority bridge capacity is an intersecting-antichain problem

The [two-bit Gold32 recovery chart](https://github.com/eliottcassidy2000/math/blob/e2f93273bc9d44d69f31955b7eab7aa26a1ec859/research/nemenyi-gold32-erased-optimum-anchors-two-round-majority.md) has a higher-dimensional model. Take one seed with phase 10 and zero free word. Put n labelled anchors on two nonempty shores, of phases 00 and 11; assign each an arbitrary word on m free bits. A bridge is any state of phase 10. Use ordinary coordinatewise majority, retaining intermediate states. This is an abstract comparison model, not a claim of higher-dimensional Gold32 instances.

**With the shore split also chosen, the exact maximum recoverable dimension is**
`binom(n,floor(n/2)+1) - (n mod 2)` for n at least two.
Thus n=2,3,4,5,6,7 anchors can generate 1,2,4,9,15,34 independent bridge bits, respectively. By contrast one round yields at most s·l nonseed bridges with s and l anchors on the two shores, since every nonseed bridge needs one input from each shore and the seed. In particular generation depth matters even before considering costs.

## Proof via column supports

Write A_j for the support of free column j among the n anchors. To generate every bridge, each A_j must meet both shores: pairs of a phase coordinate with free bit j detect either missing shore witness. For distinct i,j the patterns 10, 01, 11 of the two free bits must occur among the anchors, since the bridge seed supplies only 00. These requirements say exactly that the A_j are an intersecting antichain.

They are sufficient by the following elementary two-coordinate criterion. If every two-coordinate restriction of a word occurs among the generators, that word lies in their majority closure. For induction on a restriction of size at least three, choose three distinct coordinates, omit one from each of three restrictions, and vote. Each coordinate is correct in at least two voters. Necessity follows because two subsets of at least two voters among three intersect. Apply this to the phase pair, the two phase/free pairs for each free bit, and the free/free pairs. No other coordinates occur in the model.

For n even, [Milner's intersecting-antichain bound, with a short proof by Scott](https://people.maths.ox.ac.uk/~scott/Papers/milnershort.pdf) gives the binomial bound (the proof uses the upper middle layer for even n). With equal shores every set in that layer crosses the split, giving equality. For n=2k+1, an antichain of the unrestricted maximum size must be a whole middle layer: the random-chain bound forces the two middle ranks, and the connected regular incidence graph between those ranks forces equality in the neighborhood bound only for an empty or full layer selection. The lower middle layer is not intersecting, while the full upper middle layer contains a monochromatic subset in every split. Hence at least one set is lost. Shore sizes k and k+1, using the full upper middle layer minus the larger shore itself, attain the bound.

## How many rounds can the pair witnesses cost?

Set b_0=2 and b_(r+1)=floor(3 b_r/2). If every pair of coordinates of a target word can be witnessed initially, all restrictions of size at most b_r can be witnessed by depth r. For t≤floor(3b/2), split the t coordinates into three disjoint groups of size at least t−b, omit one group in each child, and vote. Thus all bridge words in a recoverable m-bit chart can be produced by the first r with b_r≥m+2.

Conversely, with m≥3, initially put one word of every support size two in each shore. All bridges are recoverable by the pair criterion, but no depth-r state can have more than b_r free ones, since each output 1 consumes at least two input ones. In particular the all-one bridge needs at least the first r with b_r≥m. The worst-case number of rounds is log_(3/2)(m)+O(1), not a dimension-independent constant.

## Gilbreath comparison

The [parity run locality law](https://github.com/eliottcassidy2000/math/blob/19b49b90eb4b6fc4c52f2b1ea04ad4f0218945cb/research/littlewood-gilbreath-local-projection-hull-and-shallow-parity-runs.md) has the opposite behavior: the exact locality of a depth-d parity run can grow as 2^popcount(d). A linear XOR row with at least three participating inputs already loses its equation under pairwise closure (any prescribed two values extend to even parity). The bridge construction works precisely because its obstruction is pairwise, not because majority recovers high-order Gilbreath parity or prime adjacency. Applied to the earlier [oriented-block tournament fibers](https://github.com/eliottcassidy2000/math/blob/d1060649fc18cde951d480c5a8f62e1e398fdda3/research/tournament_c3_block_fiber_shuffle_and_queries_20261214.md), this distinguishes an abstract comparison cube from the actual legal shuffle fiber.

```js
const pop=x=>x.toString(2).replace(/0/g,"").length;
const med=(a,b,c)=>(a&b)|(a&c)|(b&c);
function close(A){let P=[...new Set(A)];for(let i=0;i<P.length;i++)for(let j=0;j<i;j++)for(let k=0;k<j;k++){const z=med(P[i],P[j],P[k]);if(!P.includes(z))P.push(z);}return P;}
for(let n=2;n<=7;n++){
 const k=(n>>1)+1,D=(1<<n)-1,U=(1<<(n>>1))-1,V=D^U;
 const cols=Array.from({length:D+1},(_,x)=>x).filter(x=>pop(x)===k&&(x&U)&&(x&V));
 if(cols.length!==[0,0,1,2,4,9,15,34][n])throw Error("capacity");
 for(let i=0;i<cols.length;i++)for(let j=0;j<i;j++){
 const a=cols[i],b=cols[j];if(!(a&b)||!(a&~b)||!(b&~a))throw Error("pairs");}
 if(n<=4){const bridge=1<<cols.length, A=[bridge];for(let i=0;i<n;i++){
 const word=cols.reduce((a,b,j)=>a|((b>>i&1)<<j),0); A.push(word|((U>>i&1)?0:3*bridge));}
 const C=new Set(close(A));for(let w=0;w<bridge;w++)if(!C.has(bridge|w))throw Error("closure");}
}

```
