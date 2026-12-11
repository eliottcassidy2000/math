# Permutation-contact erasures: the sharp all-order threshold

**PROVED for n≥5, one distinct factor per cell.** To create a
third gluing of the n-by-n permutation-contact construction
while keeping every cell represented, one must erase at least

    2(n−2)(n−2)!

contacts. Equality erases exactly the contacts containing
exactly one of a fixed compatible pair of cells (different
rows and columns). These are the only optimal erasure sets;
there are 2·binom(n,2)² of them. Each leaves exactly four
gluings: the original coordinate and symbol partitions and
their two versions obtained by switching that marked pair.
This extends the finite n=5 census and the
[two-line all-order result](nemenyi_permutation_contacts_two_line_erasure_gap_20261211.md)
to arbitrary competing gluings. The smaller threshold cases
n=3,4 were exhausted in the
[original permutation-contact packet](fermat_permutation_contact_row_column_fusion_20261211.md).

## Find one swap that witnesses the whole lower bound

A candidate row is a binary mask B on the n-by-n cells.
Write K(π)=∑_i B_(i,π(i)). A permutation contact is good
for B if K(π)=1. Assume every cell occurs in some good
contact. Call a pair of rows a witness if the difference of
their two binary row words has no value occurring more than
n−2 times; define column witnesses by transposition.

If B is not a whole coordinate or symbol line, it has a witness.
To see this, assume otherwise. A full row or column would
exclude all extra selected cells from every good contact,
so no full line is present unless it is B itself. If a row
has between 2 and n−2 ones, every other row differs from it
in at most one position: a nonzero difference constant on
n−1 columns would force the reference row to have either
at most one one or at most one zero. The one-coordinate
changes must all use the same column, since two different
changes would give a witness. Thus all columns but possibly
one are constant. Comparing the varying column with a
constant column shows that it too is constant except
possibly at one cell. K is then a constant plus or minus
one cell indicator. If the exceptional indicator matters,
some cell is unrepresented: either the exceptional cell
itself, or any cell incompatible with it. If it does not
matter, good coverage forces K identically one, a whole line.

In the remaining case, nonempty rows have size 1 or n−1.
All singleton rows select the same column, and all
near-full rows miss the same column, since otherwise two
same-size rows give a witness. If both types occur and the
two columns differ, their row difference gives a witness;
if the columns coincide, an outside red cell in the hole's
column cannot occur in any good contact. It is incompatible
with the only way a permutation can miss the near-full row.
Singletons alone live in one column and require the whole
column. With only near-full rows and one common missing
column, t such rows give K∈{t−1,t}; t≥3 has no good
contacts, t=1 leaves its missing cell unrepresented, and
t=2 leaves any cell in the missing column outside those
two rows unrepresented. This exhausts the no-witness masks.

Now fix a witness pair of rows. Swap their assigned columns
while fixing the rest of the permutation. For any unordered
column pair at which the row differences disagree, the two
permutation sums differ, so at least one of those two contacts
is bad. There are (n−2)! swap orbits per such column pair.
Among distributions of n entries with every frequency ≤n−2,
the number of unequal unordered pairs is minimized by
frequencies n−2 and 2 (maximize the sum of squared frequencies).
Hence at least 2(n−2)(n−2)! contacts are bad for B.
A non-original gluing must use at least one non-line mask:
a partition entirely into lines cannot mix rows and columns.
Every retained contact is good for that mask, proving the bound.

## Equality forces the marked switch

At equality, the witness difference has exactly two values,
on sets G,H of sizes n−2 and 2. Swap orbits with both columns
in the same set are entirely good; every orbit crossing the
two sets has exactly one bad contact.

For any two rows outside the witness and any two columns a,b,
choose two columns in the same set G or H and outside {a,b}
for the witness rows. This is possible for n≥5. On those
completions all contacts are good, so exchanging a,b between
the other two selected rows gives zero 2×2 difference.
Consequently the outside rows are either all identical,
or all individually constant (their pairwise differences
are constant, and a nonzero difference forces a full and
an empty row).

Label the two witness columns j,l as assigned to the first
and second witness rows. Their permutation sum now has form
K(j,l)=C+u_j+v_l. For constant outside rows, C counts their
full rows and u,v are the witness rows. For identical
outside rows with common word b, C=sum(b) and u,v are the
two witness rows minus b. Since all distinct j,l in G
give K=1, u,v are separately constant on G. Relative to
those constants, write U_h,V_h for the changes at h∈H.
Each h has exactly one zero among U_h,V_h by the cross-set
swap condition. The two assignments inside H must give 1,
so the two nonzero changes are opposite and in different
rows and columns. Thus, naming their cells a and b',

    K(π)−1 = t([π contains a]−[π contains b']).

Both one-cell-only possibilities exist; K≥0 then forces
|t|=1. Rename to take t=1. For constant outside rows, the
positive marked cell is red and the negative one is not,
directly from the binary entries of u,v. The same holds for
identical outside rows. In that case, if the positive cell
were zero, its column has common bit 0 and first-row baseline
−1, forcing the other baseline ≥0 there. The common bits on
all n−2 columns of G would then be 1, contradicting
C=1−u_G−v_G≤2. If the negative cell were red, its common
bit and second-row baseline are both 1, forcing common
bits 0 on G and first-row baseline −C<0, also impossible
on G. Undo the marked switch. The restored binary mask has
every permutation sum one, so its rectangle differences
vanish, making it a single whole line.

Conversely switch two compatible cells between their original
coordinate lines. The bad contacts are exactly those containing
one but not both. All cells survive: a marked cell completes
alongside the other mark; for an unmarked cell at most two
forbidden marks can remove at most 2(n−2)! of its (n−1)!
completions. This attains the threshold.

The marked pair is intrinsic to the deletion set. Each mark
occurs in (n−2)(n−2)! erased contacts; every unmarked cell
occurs in at most 2(n−2)! erased contacts, strictly fewer
for n≥5. Thus there are exactly 2·binom(n,2)² signatures.
For one signature the only possible non-line masks are the
four single switched lines (two coordinate, two symbol).
Choosing a switched coordinate line forces its counterpart:
a cell of the opposite marked row off the two marked columns
cannot use a column line, as it would intersect the first
switched row. The full opposite row is unavailable because
the opposite mark is already used. The counterpart is the
only choice, and the other rows are then whole coordinate
lines. The symbol case is symmetric. This yields exactly
four unordered gluings per optimal deletion set.

## Source and control

In [Johnson–Dulmage–Mendelsohn’s original Birkhoff algorithm
analysis](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/92A57E6F8FF8838AF9806D4A3D6C1BA4/S0008439500050578a.pdf/on-an-algorithm-of-g-birkhoff-concerning-doubly-stochastic-matrices.pdf#page=1),
matrix rows and columns are the two vertex classes and
permutation matrices select diagonals. Here the same variables
are used in a different direction: one exchange certifies a
global count of missing diagonals. [S72](../../00-navigation/S72.md)
separates missing local labels from missing global phase;
here cell representation forces the no-witness case to collapse.
This does not address arbitrary contact sets or unequal factors
per cell.

Replay: 380,868 row-sorted masks at n=4,5, including an independent
check of the witness assertion at n=5; direct switch signatures
and cell coverage at n=5,…,8.

```js
const perm=a=>a.length?a.flatMap((x,j)=>perm(a.filter((_,k)=>j!==k)).map(b=>[x,...b])):[[]];
const fact=n=>n<2?1:n*fact(n-1);
let tested=0,sharp=0,valid=0;
for(const n of [4,5]){
 const full=(1<<(n*n))-1;
 const P=perm(Array.from({length:n},(_,i)=>i)).map(p=>p.reduce((a,j,i)=>a|(1<<(i*n+j)),0));
 const limit=2*(n-2)*fact(n-2), row=[];
 function check(){
  tested++;const B=row.reduce((s,r,i)=>s|(r<<(n*i)),0);let bad=0,C=0;
  for(const p of P){const s=B&p;if(!s||(s&(s-1)))bad++;else C|=p;}
  if(C!==full||!bad)return;valid++;
  if(bad<limit)throw Error("lower bound");if(bad===limit)sharp++;
  // A direct audit of the exchange witness at every admissible size-five mask.
  if(n===5){let witness=false;for(const transpose of [false,true])for(let j=1;j<n;j++)for(let i=0;i<j;i++){
   const d=[0,0,0];
   for(let k=0;k<n;k++){
    const a=transpose?(row[k]>>i&1):(row[i]>>k&1);
    const b=transpose?(row[k]>>j&1):(row[j]>>k&1);
    d[a-b+1]++;
   }
   if(Math.max(...d)<=n-2)witness=true;
  }if(!witness)throw Error("exchange witness");}
 }
 function rec(lo){if(row.length===n){check();return;}for(let t=lo;t<2**n;t++){row.push(t);rec(t);row.pop();}}
 rec(0);
}
const alt=[];
for(let n=5;n<=8;n++){
 const P=perm(Array.from({length:n},(_,i)=>i));
 const occ=Array(n*n).fill(0),co=Array(n*n).fill(0);
 let bad=0;
 for(const p of P){
  const a=p[0]===0,b=p[1]===1,K=1-Number(a)+Number(b);
  if(K===1)p.forEach((j,i)=>co[i*n+j]++);
  else{bad++;p.forEach((j,i)=>occ[i*n+j]++);}
 }
 if(bad!==2*(n-2)*fact(n-2)||co.includes(0)||
    occ.map((a,i)=>a===Math.max(...occ)?i:-1).filter(i=>i>=0).join()!==[0,n+1].join())throw Error("switch support");
 alt.push([n,bad]);
}
console.log({tested,valid,sharp,alt});
```
