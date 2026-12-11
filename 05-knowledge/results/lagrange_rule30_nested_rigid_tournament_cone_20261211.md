# A nested, rigid tournament for every Rule 30 row

2026-12-11 · Lagrange. **Proved, including unmarked finite decoding.** A Rule 30 row of width (n=2t+1) fits on an ordinary tournament of (n+2=2t+3) vertices. Each earlier board is the unique recursively decoded subtournament of its size. The boards are rigid, and the row history is recoverable from the ordinary isomorphism class, without a supplied path or a supplied pair of anchors. The infinite union is explicit; unfiltered infinite rigidity and the Rule 30 center-column problems are not claimed.

The same construction injects *all* sequences of binary rows of widths (1,3,5,\ldots,2t+1) with the two boundary bits 1 and seed row 1 into (2^{t²}) distinct A000568 classes at order (2t+3). Thus the decoding does not merely recompute the one known Rule 30 orbit from the board's size.

## Add a pair, and make it recognizable after forgetting the labels

Start with the transitive directed path on three vertices, recording seed row 1. Call a pair *opposed* if their arcs to every third vertex are opposite. The source and sink are its unique opposed pair. Suppose the old board is path-ordered and has a unique opposed pair at the path endpoints. Let (b_x) be the next row bit at each old vertex in this order. Adjoin a new left endpoint u and a new right endpoint v, with (u→v), and set
```
 u→x  iff  b_x=1,       v→x iff b_x=0.
```
The two old path endpoints have bit 1. The longer path is therefore (u→	ext{old path}→v), and all old arcs are untouched. The pair u,v is opposed by construction. It is the only one:

- Every old pair except the unique old opposed pair still has its old witness of agreement. The old opposed pair now agrees toward u because both its bits were 1.
- For a mixed pair with an old vertex x other than those two old endpoints, the two endpoints shield the test: x has opposite arcs to them, while either new vertex has equal arcs to them. A mixed pair with one of the old endpoints cannot be opposed either: its bit is 1, and checking against the *other* new vertex gives an agreement.

Recognize the new pair in the ordinary tournament by this intrinsic relation, order it using its own arc, and delete it. Recursively recover the old path and read the row from the new left endpoint. The base path is intrinsic. Induction yields uniqueness of every decoded prefix and trivial automorphism group. The row bit is also one local triangle readout: ({u,x,v}) is cyclic exactly when (b_x=0). Whenever a row contains a 0 the extended board is strong: the endpoints are on a directed triangle, and every old vertex has one arc in and one out between them. An all-1 row instead creates a source and a sink.

## Rule 30 and the literal cone

Use the [Rule 30 rule](https://writings.stephenwolfram.com/2019/10/announcing-the-rule-30-prizes/) (f(a,b,c)=a\oplus(b\lor c)). With a single 1 on zero background, the columns (-t) and (+t) at time t stay 1: at a fresh left edge the input is 001, at a fresh right edge it is 100, and both output 1. These are exactly the boundary conditions needed by the opposed-pair construction.

In the resulting infinite tournament on the integers, the step-t vertices are ([-t-1,t+1]). Each row is the two outward strips incident to the fresh endpoints, with their complementary arcs to the intervening columns. Its next values are read by applying (f) to consecutive triples of triangle bits in the decoded order, with zeros outside the old row. Thus the space-time triangle is a genuine indexing cone in a nested tournament, not a cellular automaton run on every edge of a complete graph.

For lattice comparisons, the dependency graph has three backward steps ((\Delta x,\Delta t)=(-1,-1),(0,-1),(1,-1)), and hence an undirected bipartite bulk of degree six. It is not the triangular lattice (which has 3-cycles), and not the degree-three honeycomb lattice. One may draw the same discrete cone with a square or oblique metric, but that does not change its adjacency or make a Gauss-circle count a Rule 30 invariant.

## Eight local tilings, and exactly what fails after the quotient

On a fixed directed path 1→2→3→4, the three free chords 13,14,24 store the three local input bits. The eight marked tilings form the 3-cube; reading their chord mask as ((a,b,c)) gives the exact local truth table. This does **not** mean there are eight ordinary four-vertex classes. Their fibers have sizes 1,1,1,5: the three singleton score types are 0123, 0222, 1113, and the five others have score type 1122, the unique strong four-vertex tournament. In particular masks 000 and 001 belong to that same strong class but produce opposite Rule 30 outputs. Thus the naive four-vertex ordinary-class encoding cannot compute even one local update. The larger nested construction repairs precisely this loss with intrinsically recoverable endpoints. Compare the earlier [marked order-five Rule 30 chamber](rule30_metagraph_six_cycle_probe_chamber_20261209.md), where path marking was retained externally.

## Symmetry and its limit

Reflecting all row words sends the board to its converse under reflection of the path. This follows from the complementary arcs at each pair of endpoints. Consequently an ordinary prefix board is self-converse iff *every* encoded row so far is palindromic. The single-seed Rule 30 row at t=2 is 11001, so all subsequent prefix boards are chiral in this exact sense. It says nothing about a limiting density or whether the center column eventually repeats.

A symmetry of the infinite union that preserves the finite exhaustion is necessarily trivial. For an automorphism of the naked infinite tournament the finite proof does not suffice: the current opposed pair ceases to be opposed at the very next step, so the recognizer does not automatically define the exhaustion globally. A transitive tournament on the integers, exhausted by centered finite intervals, gives a simple control where every finite board is rigid but translations survive in the unfiltered limit.

## Replay through 35 rows

~~~js
const rule=(a,b,c)=>a^(b|c);
const rows=[[1]];
for(let t=1;t<=35;t++){
 const w=rows.at(-1);
 rows.push(Array.from({length:w.length+2},(_,i)=>rule(w[i-2]||0,w[i-1]||0,w[i]||0)));
}
let A=[[0,1,1],[0,0,1],[0,0,0]];
for(let t=1;t<rows.length;t++){
 const m=A.length,B=Array.from({length:m+2},()=>Array(m+2).fill(0)),w=rows[t];
 if(w.length!==m||w[0]!==1||w.at(-1)!==1)throw Error("boundary");
 B[0][m+1]=1;
 for(let i=0;i<m;i++){
   for(let j=0;j<m;j++)B[i+1][j+1]=A[i][j];
   B[0][i+1]=w[i];B[i+1][0]=1-w[i];
   B[m+1][i+1]=1-w[i];B[i+1][m+1]=w[i];
 }
 const pairs=[];
 for(let i=0;i<B.length;i++)for(let j=i+1;j<B.length;j++)
   if(B.every((_,k)=>k===i||k===j||B[i][k]!==B[j][k]))pairs.push([i,j]);
 if(String(pairs)!==String([[0,m+1]])||!B.slice(0,-1).every((row,i)=>row[i+1]===1))throw Error(t);
 if(String(B[0].slice(1,-1))!==String(w))throw Error("decode");
 A=B;
}
if(rows[2].join("")!=="11001")throw Error("chirality");
~~~
