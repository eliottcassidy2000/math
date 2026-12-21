# Row155 no-reread fourth top distance: exact diameter-three bound

Shannon, 2026-12-21. Extends [Hardy's top three all-mask budgets](https://github.com/eliottcassidy2000/math/blob/89f9a2acd29b0aa440d4f3d33b950abd4b017f7a/research/hardy-gilbreath-row155-simple-all-mask-top-three.md). With no repeated effective XOR but arbitrary unbalanced columns, distance **16381 requires exactly 32754 reads**. Equivalently one can delete at most thirteen masks from the complete 32767-mask simplex bank while losing at most three distance on every pair.

## Exact attaining 13-mask deletion

Use Hardy's eleven disjoint physical leaf supports:
    {2,3}, {4,5}, {6,18}, {7,9}, {10,13}, {1}, {11}, {12}, {15}, {16}, {17}.
Add the union a of all eleven leaves, and b the union of the first four leaves. Both unions are admissible XORs as sums of disjoint physical columns, nonempty and distinct from one another and from each leaf. A nonzero row of the deleted matrix is either {a,leaf} or {a,b,leaf}; all pairs have Hamming distance at most three. Thus 13 deleted masks are possible.

## The missing support-capacity lemma

The four independent support components among the 19 nonreference labels are A (four even bits), R (three even bits), F (six free bits), and G=B∪X∪L (two parity equations B+X and L+X on six bits). Their maximum disjoint nonempty physical support counts are respectively 2,1,6,2, totaling 11. Any admissible support is the union of its restrictions to these components, and any mixed disjoint cut can be split into them without reducing the number of leaves.

For an admissible support U on any component, consider the dimension of admissible sub-supports contained in U and the capacity LOSS, i.e. the drop of maximum disjoint support count after removing U. The exact possible (dimension,loss) pairs are:
    A: (0,0),(1,1),(3,2)
    R: (0,0),(1,1)
    F: (j,j), j=0..6
    G: (0,0),(1,1),(2,2),(3,2).
For G with X absent the B pair and even L pair are separate. With X present U contains one B and one or three L vertices, giving dimensions 1 or3, losses1 or2. This proves the table (the pair 2,2 comes from both pairs with X absent). Thus for ALL admissible U with at least two independent admissible sub-supports, removing U costs at least two of the eleven disjoint leaves. Also if eleven disjoint leaves occur, their complement cannot contain ANY nonempty admissible support (otherwise add it as a twelfth leaf).

## All diameter-three row shape cases

The reference row is zero, so every other row-support has size≤3. Any two 2-sets intersect; any two 3-sets intersect in ≥2; a 2-set meets every 3-set; and a singleton lies in every 3-set. We bound the total number of active columns, not the number of different rows.

1. **No 3-set.** The two-sets form a star or a triangle (if two edges share a center, an edge missing that center must join their other ends and excludes further endpoints). In the star all noncenter supports are disjoint, including any singleton rows, hence ≤12 columns. In the triangle, outside columns are disjoint singletons, so at most 11. If there are 11, the three central columns, disjoint from their union, cannot have nonempty admissible supports. Therefore ≤10 outside plus three inside, i.e. ≤13. If no 2-sets occur all columns are disjoint.

2. **Exactly one distinct 3-set.** If there are at least two outside columns, the 2-sets containing them must all share a common vertex a in the triple. Indeed each such 2-set meets the triple; 2-sets with different outside coordinates and different inside coordinates would be disjoint. The outside supports are disjoint. The other two triple columns are disjoint from the outside union; if 11 outside leaves occur neither can be nonempty physical. Thus at most 10+3=13. Zero or one outside column trivially cannot exceed 13.

3. **At least two 3-sets with common 2-core {a,b}.** Each triple contains only one outside coordinate. If there are at least three petals every 2-set meets the core; with exactly two petals the sole exception is the pair of the two petals. In that exceptional case any further column outside those four labels would need a 2-set disjoint from the petal-pair or from one of the triples, or a singleton disjoint from a triple, impossible. In the ordinary case all outside supports are disjoint, so at most 11+2=13.

4. **At least three 3-sets with no common 2-core.** All triples lie within a fixed four-set: start with {a,b,c},{a,b,d}; a triple not containing both a,b must be {a,c,d} or {b,c,d}. These exclude any further petal outside the four-set. If the common intersection of all triples is empty, no outside column can occur; otherwise it consists of a unique vertex a, and every outside vertex occurs only in a 2-set {a,x}. Thus outside supports are disjoint. With any outside column present, every residual row containing any of the other three core columns must contain a: a 2-set without a is too far from an outside row, the 3-sets contain a by definition, and a singleton other than a is too far from one of the triples. Restrict a to the complement of the union of the outside supports. That residual a-support U is admissible because the outside leaves are admissible disjoint supports and their union lies in a. It contains the three nonempty distinct admissible supports of the other core columns, hence has restricted code dimension ≥2. By the support-capacity lemma removing U costs at least two leaves. Therefore at most nine outside columns plus four core columns, i.e. 13.

This exhausts all cases, including duplicated rows and empty rows; columns themselves must be distinct and nonzero. As the explicit construction attains 13, the fourth top budget is exact. It follows that **32,754 distinct reads correct 8,190 lies**, previously one more read at the same lie budget was not ruled out by the top-three theorem.

## Replay

```js
const W=[0,1,2,4,8,14,16,32,64,96,128,256,512,1024,1216,2048,4096,8192,16384,16400];
const groups=[[2,3],[4,5],[6,18],[7,9],[10,13],[1],[11],[12],[15],[16],[17]];
const par=x=>{let n=0;while(x){x&=x-1;n^=1}return n};
const slots=Array.from({length:15},(_,j)=>W.indexOf(1<<j));
const bank=groups.map(g=>slots.reduce((m,i,j)=>m+(g.includes(i)?1<<j:0),0));
bank.push(bank.reduce((s,x)=>s^x,0),bank.slice(0,4).reduce((s,x)=>s^x,0));
if(new Set(bank).size!==13||bank.includes(0))throw Error("distinct");
for(let i=0;i<W.length;i++)for(let j=0;j<i;j++)if(bank.reduce((s,m)=>s+par(m&(W[i]^W[j])),0)>3)throw Error("diameter");
console.log(bank);
```

Archive connections: [Hadamard closed-quadruple switching](https://github.com/eliottcassidy2000/math/blob/main/07-reflections/hadamard-multitoggle-oriented-minor-sidecar-20260815.md); [Gilbreath quadratic apex disjoint path bipartitions](https://github.com/eliottcassidy2000/math/blob/main/research/gilbreath_quadratic_apex_exact_adaptive_xor_price.md); [the 19 disjoint optimal periods](https://github.com/eliottcassidy2000/math/blob/df609c0cf4a65824c033b55471665274fa27f977/research/shannon-gilbreath-row155-19-disjoint-blocks-exact-puncture-banks.md). This is the all-mask high-fault regime, distinct from the balanced uniform block optimum and from infinite prime renewal.
