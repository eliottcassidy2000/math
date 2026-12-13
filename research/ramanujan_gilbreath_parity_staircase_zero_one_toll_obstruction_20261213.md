# A depth-independent obstruction to parity-only Gilbreath staircases

The [endpoint parity-toll certificate](https://github.com/eliottcassidy2000/math/commit/8dd8593a7355d954590f5319f6eb00bdfdf19125) separates reachability from height in the proposed two-sided staircase. The cheapest unrestricted path, however, never pays more than **one**, at any depth. For a fixed tall source the answer is different. This locates a precise limitation of the certificate without asserting a counterexample on prime gaps.

## Exact cheapest toll and the odd address

Fix a top parity word p₀,…,p_d. Fill the triangle by adjacent XOR. For an edge from a parent to its child charge the parity of the other parent. Equivalently the toll is one exactly when the chosen edge changes parity. Read paths backward from the apex down to some leaf.

- An odd apex has exactly one zero-toll path. Its parents have opposite parity, and the path must always choose the odd one.
- An even apex has a zero-toll path if and only if the whole top word is zero. Indeed, a zero path from an even apex has even selected cells and even siblings. Starting with the single leaf and adding endpoints in reverse order, the sibling parity at a step contains the newly added bit with coefficient one. The forward expansion therefore forces every bit zero.
- Every other even apex has minimum toll exactly one, not just at least one. Take an odd cell in the ancestor cone of maximal forward depth; all higher rows in that cone are even. Follow a path to this cell, paying zero until the last step into the odd cell, where the sibling is also odd and the toll is one. Then follow the unique odd zero path to a leaf.

There is a literal marked-address dictionary. On vertices 0,…,d+1, the tournament arc over a cut pair i<j records the parity of interval [i,j−1] relative to the orientation of a fixed ascending reference. Legal boards are the Pascal-consistent ones, not all tournaments; their adjacent arcs recover the top word. For an odd apex the zero path is a length-d left/right address. Conversely, fix any such path and require its leaf bit one and every sibling bit zero. The same triangular inversion solves for a unique top word. This identifies odd-apex boards with all d-bit words, and hence also with the marked first-d parity words of shortcut Collatz: the branch multiplier is odd, so adding 2^j toggles the next branch without changing the first j. This is an exact finite correspondence of addresses, not a transfer of either infinite conjecture.

## A sharp failure example at every depth

Choose the half-gap heights a_i=2+p_i for **any** prescribed top parity. The actual first difference row is binary, so the entire triangle below it is safe. The parity-toll upper envelope nevertheless equals 2 plus the apex parity at every cell. The cheap-path theorem gives the lower bound: an odd apex uses an odd leaf of height 3 at no toll, a nonzero even cone uses an odd leaf of height 3 at toll one, and an all-zero cone uses a height-2 leaf at no toll. Conversely the parity difference of the endpoints dictates the parity of the total toll, so no leaf can deliver more than 2 plus the apex parity. Thus the uncorrected envelope marks every cell orange, including arbitrarily deep ones. Knowing the true first row or sharing the two-parent histories fixes this example. This explains why the [shared numerical defect ledger](https://github.com/eliottcassidy2000/math/blob/9c0d911bcb0c2e16bf9a9028623a0f00957c8aec/research/fermat_gilbreath_shared_defect_budget_all_depths_20261213.md) and the [cap-three interval predicate](https://github.com/eliottcassidy2000/math/blob/35771414b4ecd24d09d5fb08407e755b01119334/research/ramanujan_triangular_grid_zero_seed_residual_gilbreath_20261213.md) carry information the cheapest path alone cannot retain.

## Restricting the starting leaf changes the answer

With independent fair top bits conditioned on an odd apex, every zero path is equally likely by the exact address bijection. The terminating index is therefore Binomial(d,1/2). In particular, for a **fixed** leaf bank S the conditional probability of an eligible zero path is exactly
```
2^(-d) sum_{i in S} binom(d,i).
```
When the apex is even and the top word uniform subject to even parity, the expected number of one-toll paths is d: each path has d admissible single toll positions and precisely one input for each. This includes the all-zero word, which has no one-toll path.

For any leaf i, regardless of whether the apex parity is prescribed, the same triangular transform says that for a fixed path to i the d sibling bits are independent fair bits (conditioning on the apex fixes the unique leaf bit). Thus by a union bound
```
Pr(some path to i has toll ≤ t)
 ≤ binom(d,i) 2^(-d) sum_{j=0}^t binom(d,j).
```
An off-center source can be expensive in this model despite the universal free/one-toll path. For example if the two binary entropies of i/d and t/d sum to less than one, the bound decays exponentially. This is a finite independent-parity model; primes are not asserted to give these distributions.

The next useful version of the two-slope test must restrict the routes to leaves carrying sufficient height, or replace sibling parity by certified positive height or overlapping-cone information. No inequality forcing the orange region away from the red wall for actual primes is proved here.

## Replay

```js
function toll(a){
 const n=a.length,inf=n+1;let p=a.slice(), C=a.map((_,i)=>a.map((_,j)=>i===j?0:inf));
 for(let r=n-1;r>0;r--){
  C=Array.from({length:r},(_,i)=>a.map((_,j)=>Math.min(C[i][j]+p[i+1],C[i+1][j]+p[i])));
  p=p.slice(1).map((x,i)=>x^p[i]);
 }
 return [p[0],C[0]];
}
function choose(n,k){let x=1;for(let j=1;j<=k;j++)x=x*(n-j+1)/j;return x;}
let checks=0;
for(let n=1;n<=12;n++){
 const bins=Array(n).fill(0);
 for(let w=0;w<1<<n;w++){
  const a=Array.from({length:n},(_,i)=>w>>i&1),[p,C]=toll(a);
  if(Math.min(...C)!==(!p&&w?1:0))throw [a,C];
  if(Math.max(...C.map((t,i)=>2+a[i]-t))!==2+p)throw [a,C,"height"];
  if(p){if(C.filter(x=>x===0).length!==1)throw [a,C];bins[C.indexOf(0)]++;}
  checks++;
 }
 if(bins.some((x,i)=>x!==choose(n-1,i)))throw bins;
}
console.log(checks);
```
