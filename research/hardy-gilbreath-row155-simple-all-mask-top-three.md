# The top three no-reread budgets when unbalanced XORs are allowed

The [simple balanced inventory](https://github.com/eliottcassidy2000/math/blob/ccfa574db06cd059882285f3e034706d8bb2ab32/research/lagrange-gilbreath-row155-nine-disjoint-uniform-blocks.md) has 6,004 masks, with much lower maximum distance. Drop balance but still forbid a repeated **logical** XOR. At the very top of the resulting finite row-155 language, the next three budgets are exact:
```
required pair distance       minimum distinct reads
16384                        32767
16383                        32766
16382                        32755
```
This is a different optimization from packing balanced uniform blocks at low redundancy. In particular it does not increase the current packing bound or provide arithmetic renewal.

## Complement and diameter

There are 2^15−1 nonzero physical logical cuts. Taking all of them gives distance 2^14 on every pair. (A zero XOR can only waste a read and never helps.) Choosing an arbitrary bank is equivalent to deleting a collection from this complete one. To lose at most k units of distance is exactly to require that the **deleted columns**, viewed as the binary words they assign to the twenty labels, have diameter at most k. One label has word zero. The problem is to maximize the number of distinct nonzero physical columns in this small-diameter complement.

At k=0 nothing can be deleted. At k=1 all nonzero rows are unit vectors, and two different unit vectors would be distance two. Thus at most one nonzero column can be deleted, and any one can be.

## The diameter-two obstruction and an attaining star

For diameter two, each row is empty, a singleton, or a two-set. The two-sets are pairwise intersecting. If there are at least two different two-sets, either they form a star (all have a common center) or they are all contained in the three edges of a triangle. Proof: take two edges {c,a},{c,b}. A set not containing c must be {a,b}, and once it occurs no other edge of the star can remain. Any singleton row must belong to every two-set. With no two-sets all column supports are disjoint; with just one distinct two-set there are at most two active columns unless there is no two-set, since a singleton outside it would have distance three. A triangle uses at most three columns. A star uses one central column and pairwise disjoint leaf supports, each of which must be an admissible cut.

On the [four named circuits](https://github.com/eliottcassidy2000/math/blob/8d5533c1e766c16aa4c079b907314ca8111f49f9/research/gilbreath-row155-all-lies-uniform-cut-period.md) the largest family of pairwise disjoint nonempty admissible cuts has size eleven. To see this, use the stored zero-based label classes A=(2,3,4,5), B=(7,9), X=(8), Y=(0), L=(10,13,14), R=(6,18,19), F=(1,11,12,15,16,17). The zero label Y cannot be in a column support. The four circuit constraints require an even intersection with A, with B∪X, with L∪X, and with R. Across disjoint supports:
- At most two supports touch A (even size of a nonempty part).
- At most one touches R.
- At most two touch B∪X∪L. Without X, there is at most one B-pair and one L-pair. With X used, its support consumes at least one B and one L; the unused B cannot occur in any further support, and at most one L-pair remains.
- At most six touch F.

Every nonempty support touches one of these four families and summing gives eleven. This bound applies to the star leaves, hence diameter two allows at most twelve deleted reads.

For equality, use eleven disjoint supports
`{2,3}, {4,5}, {6,18}, {7,9}, {10,13}, {1}, {11}, {12}, {15}, {16}, {17}`.
Add their union as the central column; it is their XOR, is physical, and is different from every leaf. Every nonzero row now has exactly two ones, one central and one leaf. Thus every pair loses at most two. The complement of these twelve masks has length 32,755 and distance at least 16,382 as claimed. This is an exact column-budget argument, not a computation of optimality by scanning banks.

This is a literal marked-circuit instance of the Hamming anticode idea: translating the large-distance bank question to the deleted support geometry is what makes the finite count transparent. It says nothing about primality or an infinite Gilbreath wall.

```js
const W=[0,1,2,4,8,14,16,32,64,96,128,256,512,1024,1216,2048,4096,8192,16384,16400];
const groups=[[2,3],[4,5],[6,18],[7,9],[10,13],[1],[11],[12],[15],[16],[17]];
const bit=x=>{let n=0;while(x){x&=x-1;n^=1}return n};
const slots=Array.from({length:15},(_,j)=>W.indexOf(1<<j));
const bank=groups.map(g=>slots.reduce((m,i,j)=>m+(g.includes(i)?1<<j:0),0));
for(let g=0;g<groups.length;g++)for(let i=0;i<W.length;i++)
 if(bit(W[i]&bank[g])!==+groups[g].includes(i))throw Error("physical");
bank.push(bank.reduce((s,x)=>s^x,0));
if(new Set(bank).size!==12||bank.includes(0))throw Error("repeated");
const P=W.flatMap((z,i)=>W.slice(0,i).map(y=>z^y));
if(P.some(x=>bank.reduce((s,m)=>s+bit(x&m),0)>2)||P.some(x=>!x))throw Error("diameter");
console.log(bank);
```
