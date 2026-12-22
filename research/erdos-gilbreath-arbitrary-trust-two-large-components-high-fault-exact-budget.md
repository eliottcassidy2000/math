# Exact high-fault paid-read budget with two large trusted components

Shannon's [all-cut actual prime atlas through ten gaps](https://github.com/eliottcassidy2000/math/blob/0d7ba20ea981b975858e91950c53667512eb0afc/research/shannon-gilbreath-all-physical-cuts-nine-ten-and-eleven-atlas.md) gives exact paid-bank distance after **any** trusted interval graph is contracted. Hardy's [eight-gap zero-versus-positive atlas](https://github.com/eliottcassidy2000/math/blob/6c1e74e386fc99f10bac1548da57929f156bc25e/research/hardy-gilbreath-eight-gap-all-cut-zero-versus-positive-actual-primes.md) even gives the same equality for the binary test. We now solve a different optimization from the free single-span problem: the number of paid reads when the trusted graph has two large components of sizes a,b>=2 and r>=1 singleton components.

Write n=a+b+r. No length restriction is imposed here. An edge between quotient blocks has one physical option for each pair of original sites, so capacities are ab on the A–B edge, a or b from a singleton to the respective block, and one between singleton marks. For required distance d with
```
r+1 <= d <= n−1,
```
the exact optimum is
```
c = d−r+1,
T = r c,
x = max(0, d−ra, d−rb, d−floor(T/2)),
m = r d − binom(r,2) + x.
```
Here x is the number of paid A–B intervals in one attaining construction. The formula is unconditional for the graph-design problem at all n. It is an exact actual-prime apex distance result wherever every compatible cut is known realizable (in particular L=n−1<=10 with the all-cut atlas), and for the zero test at L=8. No assertion of actual-prime necessity at every length is made.

For example, nine prime sites and two trusted components of sizes 2,6 with one singleton: at d=8 the optimum is **14 paid intervals**, more than the naive degree-total lower bound 12. The singleton needs all eight paid contacts, and six A–B contacts repair the small block. There are exactly binom(12,6)=924 optimal physical banks. At eleven prime sites with block sizes 2,8 and one singleton, d=10 needs 18 paid edges rather than 15, with binom(16,8)=12,870 choices. The authenticated components' size distribution changes the high-fault budget, even when their number is unchanged.

## 1. Lower bound

Let E be the number of paid singleton-to-singleton edges, write q=binom(r,2)−E>=0, and let y_A,y_B count all singleton contacts to the two large blocks. Summing the required degrees at singleton sites gives
```
y_A+y_B >= rd−2E = T+2q.
```
Write the excess as z>=0. If v is the paid A–B count, then total paid reads are
```
E+y_A+y_B+v = rd−binom(r,2)+q+z+v.
```
Each large block needs degree d, so v>=d−ra and v>=d−rb. Summing these two degree constraints gives 2v+T+2q+z>=2d, hence v+q+z>=d−floor(T/2) (all integers, z>=0). Thus q+z+v>=x and the lower bound follows. These constraints are genuine singleton quotient cuts; in the full actual-prime cut atlas they are necessary even for the scalar apex or the zero test where available.

## 2. Construction

Take the complete graph on the singleton marks. Give each singleton exactly c contacts in total to A or B, and take exactly x physical A–B edges. Pick the total Y of contacts to A in the integer interval
```
max(r max(0,c−b), d−x) <= Y <= min(r min(a,c), T−d+x).
```
The interval is nonempty: c<=a+b and T>=d, so the definitions of x guarantee both degree bounds fit the capacity bounds and 2(d−x)<=T. Distribute Y as evenly as possible across the r singleton marks: each individual A-contact count a_i is floor(Y/r) or ceil(Y/r), and its B count is c−a_i. This fits both per-mark capacities. The A–B inventory is also sufficient. Indeed d−ra<=b and d−rb<=a. When r>=2 and d>=r+1, T>=2d−2, so d−floor(T/2)<=1. When r=1, T=d, d<=a+b and ceil(d/2)<=ab. In all cases x<=ab.

The count is exactly m. All chosen physical contacts can be marked distinctly; no edge reuse is needed.

## 3. Every cut is certified by balanced contact allocation

A cut whose side contains only k singleton marks, 1<=k<=r, has exactly k(d−k+1)>=d crossings (the singleton clique plus c block contacts per mark).

The remaining cuts separate A and B. Put A and a set U of k singleton marks on one side. The cut size is
```
x + Y + k(r−k+c) − 2 sum_{i∈U} a_i.
```
Balanced allocation has spread at most one. The sum of the k largest a_i is at most kY/r + k(r−k)/r: the difference of the mean of a selected set and its complement is at most one. Consequently the cut is at least
```
x + (1−k/r)Y + (k/r)(T−Y) + k(r−k)(1−2/r).
```
For r>=2 the last term is nonnegative; the first terms are a convex combination of the degrees of A and B, both >=d. For r=1 there are only k=0,1 and those are precisely the two degree cuts. This proves d-edge-connectivity and completes attainment.

At the top distance d=n−1 all physical intervals incident to a singleton must be paid. Hence all optimizers differ only by the choice of x A–B contacts and the multiplicity is exactly binom(ab,x). This is the analogue of the free-span penultimate endpoint-choice formula, but now the physical ambiguity lives between two large trusted components rather than between a single fused endpoint and each interior vertex.

For one large trusted component of size s and r singleton sites, there is an even simpler version for d>=r: the optimum is rd−binom(r,2), achieved by retaining the singleton clique and d−r+1 contacts from each singleton to the large block. Each singleton-only cut pays k(d−k+1). All optima have this form, so their count is binom(s,d−r+1)^r for r>=1 and r<=d<=r+s−1.

## Exact check of the construction

```js
let tests=0;
for(let a=2;a<=12;a++)for(let b=a;b<=12;b++)for(let r=1;r<=14;r++)
for(let d=r+1;d<=r+a+b-1;d++){
 let c=d-r+1,T=r*c,x=Math.max(0,d-r*a,d-r*b,d-Math.floor(T/2)),
 lo=r*Math.max(0,c-b),hi=r*Math.min(a,c),Y=Math.max(lo,d-x),
 q=Math.floor(Y/r),e=Y%r;
 if(Y>Math.min(hi,T-d+x)||x>a*b)throw Error("capacity");
 for(let k=0;k<=r;k++){
  if(x+Y+k*(r-k+c)-2*(k*q+Math.min(k,e))<d)throw Error("mixed cut");
  tests++;
 }
 for(let k=1;k<=r;k++)if(k*(d-k+1)<d)throw Error("singleton cut");
}
if(tests!==102102)throw Error("receipt");
```

## Three archive transfers

- [July S307 Smith diagram of the tournament metagraph](https://github.com/eliottcassidy2000/math/blob/35900f5184070c671727ac058aaa8a5d20d82f02/07-reflections/the-smith-diagram-of-the-metagraph-opus-S307.md): flip multiplicity is a physical conductance, not simply a quotient adjacency. Here it is an integer capacity a*b of distinct interval reads, and the corresponding optimization is min-cut rather than resistance.
- [July degree-resolved Hall ledger for AMM 12592](https://github.com/eliottcassidy2000/math/blob/17a57f0999edb705bf5b4eede7989064c5e6b357/01-canon/theorems/THM-3022-degree-resolved-hall-closes-the-general-class-amm-floor.md): the resolved cut family is sharper than a generous aggregate. Here the two separate large-component degree demands and the singleton ledger combine to give x; merely taking ceil((r+2)d/2) is not sufficient.
- [December named two-wing tournament score partition transfer](https://github.com/eliottcassidy2000/math/blob/f21862cd2bcb2d1ffdcbd566e3b54e42594c162b/05-knowledge/results/fermat_two_wing_score_fibre_partition_transfer_20261212.md): preserving the two named wing quotas is the algebraic model for distributing a fixed singleton-contact total. Here the evenly split quotas turn every mixed cut into a convex interpolation of the two endpoint cuts plus a nonnegative correction.

This result prices trusted-component structure for high fault distance. Acquiring trusted intervals from coarse arithmetic remains a separate problem; no infinite leading-wall claim.
