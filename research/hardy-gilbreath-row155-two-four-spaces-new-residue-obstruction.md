# Row 155: two marked four-spaces force a new integer overhead at distance 1 mod 40

The [76-read exact balanced block](https://github.com/eliottcassidy2000/math/blob/093e4a558ae30041fb5c7ab8b9cc1a9090c1ae0b/research/gilbreath-row155-uniform-period-40-exact-76-physical-reads.md) attains the uniform period. The separate minimum-length problem has a further obstruction. If f(d) is the minimum number of fixed physical XOR reads with pairwise distance at least odd d, then
```
f(d) ≥ ceil((19d+9)/10) + 1   for d≡1 mod 40.
```
This adds residue 1 to the [previously excluded tight residues 9,19,29](https://github.com/eliottcassidy2000/math/blob/8d5533c1e766c16aa4c079b907314ca8111f49f9/research/gilbreath-row155-all-lies-uniform-cut-period.md). It is a lower bound, not an assertion that the extra unit is sufficient on this residue.

## A four-space needs five half-excess units

Suppose a bank reaches the old lower bound. Append one XOR equal to the parity of all its output coordinates; all extended words have even weight and mutual distance at least D=d+1. There are now L=ceil(19D/10) columns. When d≡1 mod40 we have D≡2 mod40 and L=(19D+2)/10. Since twenty binary words have total pair distance at most 100L, their total excess above the baseline D is at most 100L−190D=20.

For each nonzero difference x put e_x=(weight(x)−D)/2, a nonnegative integer. Restrict the physical linear forms to a four-dimensional binary subspace W all of whose nonzero elements are differences of words. Pad with 2D−L identically zero columns; these do not change any distance. The vector of sixteen column multiplicities on W has total 2D and each nontrivial Walsh coefficient at x is −4e_x. Fourier inversion gives
```
c_y = D/8 − (1/4) Σ_(x∈W, x≠0) e_x (−1)^(x·y).
```
At y=0 this forces E_W=Σe_x≡D/2≡1 mod4. Comparing every y with zero also forces Σ_(x·y=1) e_x to be even. Equivalently the XOR of the vectors with odd e_x is zero. Thus E_W cannot equal one; it is at least five.

## Spend the full allowance and still miss one label

For the [published 20-word coordinate board](https://github.com/eliottcassidy2000/math/blob/093e4a558ae30041fb5c7ab8b9cc1a9090c1ae0b/research/gilbreath-row155-uniform-period-40-exact-76-physical-reads.md), take the two binary spans
```
W1 = <16,32,64,16384>,   W2 = <32,64,128,1024>.
```
Every nonzero vector of either span is the XOR of two actual words. The intersection is <32,64>, and each of its three nonzero vectors occurs as a difference in at least two unordered word pairs (already in {0,32,64,96}). Thus the half-excess summed over actual unordered pairs is at least E_W1+E_W2≥10. This exactly exhausts the entire distance-sum slack of 20. All columns of the parity-augmented bank must therefore be balanced 10|10, and no pair whose difference lies outside W1∪W2 can have any excess.

But the word 1 has **no** difference in W1∪W2: it is the only word with its low bit set, and both spans have that bit zero. So its distance to each other word would be exactly D. Its row sum would be 19D. A balanced L-column bank instead gives each word total distance 10L=19D+2. This contradiction proves the new residue exclusion.

The mechanism is not merely a larger uniform modulus: it prices two overlapping marked difference charts and uses a word outside both charts. It does not alter the 76-read construction or assert a wheel or prime-gap bound.

```js
const C=[0,1,2,4,8,14,16,32,64,96,128,256,512,1024,1216,2048,4096,8192,16384,16400];
const span=B=>B.reduce((a,b)=>[...a,...a.map(x=>x^b)],[0]);
const X=span([16,32,64,16384]),Y=span([32,64,128,1024]),m=new Map();
for(let i=0;i<C.length;i++)for(let j=0;j<i;j++){
 const x=C[i]^C[j];m.set(x,(m.get(x)||0)+1);
}
if(new Set(X).size!==16||new Set(Y).size!==16)throw Error("dimension");
for(const x of new Set([...X,...Y]))if(x&&(m.get(x)||0)<(X.includes(x)&&Y.includes(x)?2:1))throw Error(x);
for(let j=0;j<C.length;j++)if(j!==1&&(X.includes(1^C[j])||Y.includes(1^C[j])))throw Error("isolated");
```
