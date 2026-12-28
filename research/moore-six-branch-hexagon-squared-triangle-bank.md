# Hexagonal branch loops recover exactly the squared triangle bank

**Proved conditional identity for any diameter-two Moore graph of degree d>=3; verified at Petersen and Hoffman–Singleton. Existence at d=57 remains open.** Motivated by the corpus exchange 3 (lines 223–348, read fully) distinguishing directional recurrence from return of a named state, and the collaborators' fixed-edge triangle/square/pentagon bank identities.

Root the graph. The d branches have s=d−1 leaves each; any distinct two branches have a perfect matching P_ij by the girth-five and diameter-two conditions. Write transport products in walk order (row matrices); P_ji=P_ij^-1. For fixed oriented branch edge i->j let
    T_k=P_ij P_jk P_ki (k≠i,j),
    S_ij=sum_k T_k²,
    H_ij=sum_{i,j,k,l,m,n all distinct} P_ij P_jk P_kl P_lm P_mn P_ni.
Then the exact full s-by-s identity is
    H_ij = (d−3)(d²−10d+26) J + (2d²−19d+40) I − S_ij.
At d=57 it is **H_ij=146070 J + 5455 I − S_ij**. Thus the full named hexagon bank determines a second moment of *actual repeated triangle transport*, not just the triangle sum J−I. No assumption that all triangle permutations belong to Gewirtz's automorphism group is needed.

## Proof

Let B be the block leaf adjacency with diagonal blocks zero, off-diagonal blocks P_ij. On the direct sum of centered leaf spaces the Moore adjacency relation A²+A=(d−1)I+J yields B²+B=sI: length-two paths via branch parents contribute block J and vanish on centered spaces. Thus B³=dB−sI, B⁴=dsI−(2d−1)B, B⁵=(d²+d−1)B−s(2d−1)I. The triangle bank on a fixed oriented edge has centered action −I (off-diagonal block of B²). The unrestricted closed triangle bank at a branch is −sI (diagonal block of B³). The unrestricted four-step bank with fixed first edge is dI; the unrestricted four-step closed bank based at one branch is dsI. The unrestricted six-step bank with fixed first edge is (d²+d−1)I. These matrices are on the centered space, and conjugation by a named matching preserves each scalar.

To restrict the six branch positions to be pairwise distinct, use the partition lattice on positions 0,...,5, positions 0 and 1 prescribed i,j. For a partition, sum over all assignments of branch labels to its blocks, imposing equality within each block but *not* inequality between distinct blocks except adjacent positions, which must differ. Weight by the Möbius coefficient product over blocks of (-1)^(size−1)(size−1)!. Adjacent equalities give zero. This counts exactly the injective assignments because the sum over refinements of their equality partition is zero unless all labels are distinct.

There are 41 contributing partition patterns, written in restricted-growth digit notation where 0,1 denote the fixed labels and other digits are summation variables. Delete cyclic immediate reversals a,b,a by cancelling the transports; retain every original adjacency inequality on the labels even if the corresponding edge was erased. The following partition ledger records weighted centered contributions; it suffices to check each pattern by cancellation or by multiplication of the stated unrestricted banks.

**Length two reduced** (all paths reduce to identity; counts are chromatic counts of the original pattern graph with 0,1 fixed).
- 010101: coefficient 4, count 1.
- 010102, 010121, 010201, 010202, 012101, 012121: coefficient −2 each, two-edge tree count s.
- 010212, 012021, 012102: coefficient −1 each, triangle count s−1.
- 010203, 012131: coefficient +2 each; 010232, 012103, 012321: coefficient +1 each, three-edge tree count s².
Total: 4−12s−3(s−1)+7s² = 7−15s+7s².

**Length four reduced.** The reduced four-cycle has four distinct abstract labels; assignments still permit nonadjacent collisions unless forbidden. Its base may have moved by the initial spur; transporting scalar results back preserves them.
- 010123, 010231, 012123, 012301, 012303, 012323: coefficient +1, ordinary fixed-edge four-bank dI.
- 010213, 012031: coefficient +1, the marked labels 0,1 are opposite in the residual square. Two independent length-two bridges along its two sides each act as minus the direct matching, so product I.
- 012023, 012132, 012302, 012313: coefficient +1, fixed-edge square with an extra chord inequality from the erased spur. Without that inequality the bank is dI. Equality at chord endpoints makes the square retrace two edges, with s choices for its remaining free label and identity transport. Subtract sI, leaving (d−s)I=I. This retained inequality is crucial; deleting edges without retaining their label constraints gives a wrong answer even at d=3.
- 010234, 012341: coefficient −1, only one fixed label lies in residual square, bank dsI.
- 012134, 012304, 012324, 012343: coefficient −1, fixed-edge four-bank and one spur-only free vertex, s choices, dsI.
Total: 6d+2+4(d−s)−6ds = 10d+2−4s−6ds.

**No immediate reversal.** The only possible remaining collisions are among three antipodal pairs of the six positions.
- 012034, 012314, 012342: coefficient −1. Two triangles meet at one repeated branch. One has a fixed edge, the other unrestricted; centered bank (-I)(-sI)=sI after transport to the repeated branch. Total −3sI.
- 012013, 012032, 012312: coefficient +1. Two triangles share a marked edge. Sum the second triangle over its free vertex first (−I at its named base), then the first (−I). Total +3I.
- 012012: coefficient −1, literal twice-around triangle transport, exactly −S_ij.
- 012345: coefficient +1, unrestricted six-step bank (d²+d−1)I.

Combine all scalars:
    d²+d−1 + (7−15s+7s²) + (10d+2−4s−6ds) −3s+3
    = 2d²−19d+40.
Hence the claimed centered identity. Every permutation fixes the constant vector, so row and column sums determine the remaining constant-mode action: H has row sum (d−2)(d−3)(d−4)(d−5) (zero at d=3), S has row sum d−2. Solving for coefficient of J gives (d−3)(d²−10d+26). This proves the full identity.

## Consequences

For d=57, entrywise S is nonnegative with row sum 55; hence H diagonal entries lie between 151470 and 151525 and off-diagonal entries between 146015 and 146070. More sharply, trace(H)=56*151525−2 sum_k c2(T_k), because the triangle transports are derangements and only 2-cycles are fixed by their squares. Thus hexagon returns count the exact total number of 2-cycles in the triangle bank. If the transports are Gewirtz automorphisms, adjacent-image counts in the hexagon bank also determine the adjacent-image sum of their squares exactly: 146070 times 560 minus that sum. Neither an elementwise class menu nor the lower first-moment banks can simply be substituted for the squares.

For d=3 the formula gives I−S=0, since the unique triangle is a transposition. For d=7 it gives 20J+5I−S, tested against all 42 oriented branch pairs of the Hoffman–Singleton graph from its five pentagons, five pentagrams and cross rule l=ik+j mod5, with zero matrix discrepancies. See replay below.

## Cross-topic placement and next test

- [Rooted Moore branch chart](https://github.com/eliottcassidy2000/math/blob/main/research/moore-branch-holonomy-exceptional-six-name-dynkin-chart.md) and [pentagon flatness versus squared rooted triangle](https://github.com/eliottcassidy2000/math/blob/main/research/moore-pentagon-flatness-triangle-holonomy-square.md) already distinguish one named return from two. The new result concerns the entire simple-branch hexagon bank, not individual geometric pentagon flatness.
- [Three-branch observation](https://github.com/eliottcassidy2000/math/blob/main/research/moore-three-branch-cover-holonomy-exact-observation.md) retains a named cross-branch transport before aggregation. Here the collision partition requires retaining the twice-traversed triangle even after the centered first-moment matrix becomes scalar.
- [Spin clock](https://github.com/eliottcassidy2000/math/commit/b21ac137bd04695574f6c3253e88a603f8789e62) distinguishes sign-lift and direction; this Moore calculation is a finite example of an observable that first sees the square of a hidden return. No literal quaternionic representation of the Gewirtz action is claimed.
- [Perpendicular tiling holonomy](https://github.com/eliottcassidy2000/math/blob/main/research/lagrange_overlapping_tilings_perpendicular_diagonal_holonomy_20261212.md) keeps actual cyclic registration. Here retaining equality constraints on erased spurs is the exact analogue, not merely counting paths after a quotient.

Open: enforce the hexagon bank jointly with the named triangle/square/pentagon ledgers under Gewirtz orbit constraints. In particular can the allowable S_ij, including trace and adjacent-image read, be incompatible with all coupled branch matchings? No existence obstruction is yet proved.

## Exact small control (JavaScript)
```js
const adj=(a,b)=>{
 if(a===b)return false;
 const t=a<25?0:1,u=b<25?0:1,i=Math.floor((a%25)/5),j=a%5,k=Math.floor((b%25)/5),l=b%5;
 if(t===u)return i===k&&((j-l+5)%5===(t?2:1)||(l-j+5)%5===(t?2:1));
 return t===1?adj(b,a):(i*k+j)%5===l;
};
let all=Array.from({length:50},(_,i)=>i),nb=all.filter(i=>adj(0,i)),fib=nb.map(i=>all.filter(j=>j!==0&&adj(i,j))),d=nb.length,s=d-1;
let P=fib.map((a,i)=>fib.map((b,j)=>i===j?null:a.map(v=>b.findIndex(z=>adj(v,z)))));
let err=0;
for(let i=0;i<d;i++)for(let j=0;j<d;j++)if(i!==j){
 let H=Array.from({length:s},()=>Array(s).fill(0)),S=Array.from({length:s},()=>Array(s).fill(0));
 const perm=(a,x)=>{for(let p=0;p<a.length;p++)x=P[a[p]][a[(p+1)%a.length]][x];return x;};
 function rec(a){if(a.length===6){for(let x=0;x<s;x++)H[x][perm(a,x)]++;return;}for(let k=0;k<d;k++)if(!a.includes(k))rec([...a,k]);}
 rec([i,j]);
 for(let k=0;k<d;k++)if(k!==i&&k!==j)for(let x=0;x<s;x++){let y=perm([i,j,k],x);S[x][perm([i,j,k],y)]++;}
 for(let x=0;x<s;x++)for(let y=0;y<s;y++)if(H[x][y]!==20+5*(x===y)-S[x][y])err++;
}
console.log({d,s,err}); // d=7,s=6,err=0
```
