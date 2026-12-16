# Complete rational 5-adic test for norm-118 deficiency cycles

For the conditional Moore-57 norm-118 chart, let l₁,…,l_c be the deficiency cycle lengths, and let u₅(l)=l/5^v₅(l). The earlier [coprime-cycle obstruction](https://github.com/eliottcassidy2000/math/blob/c6389f3ff7d18286b4321cca6b6da944ea77be6b/research/moore57-norm118-deficiency-cycle-five-adic-isotropic-filter.md) extends to **all** possible cycle lengths: after the square-determinant condition c odd, the necessary and sufficient criterion for the Gram to be isometric to the identity over Q₅ is
```
∏ u₅(l_i) is a square modulo 5.
```
Only 7,328 of the 14,647 lists surviving the determinant test pass. This is rational local compatibility, not an integral square root over Z₅, an embedding, or an existence claim.

## Separate the global all-ones contact

Let R be the deficiency adjacency and G=7I−R+J on 59 points. Border by the all-ones column and bottom entry −1. The Schur complement in −1 gives G, whereas that in 7I−R gives −1−59/5=−64/5. Hence over Q₅
```
G ⊥ ⟨−1⟩ ≅ (⊥ over cycles of 7I−A_cycle) ⊥ ⟨−64/5⟩.
```
For l prime to five, the cycle constant line has norm 5l and its orthogonal complement has unit determinant. Thus the odd-valuation residue is exactly the one-dimensional form ⟨l mod 5⟩.

For 5|l, eliminate the internal path of length l−2. Its determinant is p_(l−2), with p₀=1, p₁=7 and p_{i+1}=7p_i−p_{i−1}; modulo five p_i=i+1, so the eliminated block is unimodular. On the two adjacent anchors the Schur complement has diagonals 7−p_(l−3)/p_(l−2) and off-diagonals −1−1/p_(l−2). The sum and difference vectors diagonalize it with coefficients
```
2[p_(l−1)−p_(l−2)−1]/p_(l−2),
2[p_(l−1)+p_(l−2)+1]/p_(l−2).
```
The exact arithmetic below checks every multiple of five up to 59. Their valuations are v₅(l)+1 and v₅(l), and **both** normalized unit parts are u₅(l) modulo five. Exactly one valuation is odd. Thus every cycle contributes the same formula to the odd residue, including cycles divisible by 25.

By [Springer's residue theorem](https://www.math.uni-bielefeld.de/lag/man/379.html), the Witt class of the odd-valuation residue is invariant under Q₅ isometry. The border contributes normalized unit −64≡1. The identity bordered by −1 has zero odd residue. With c odd the residue dimension c+1 is even, so vanishing over F₅ is exactly the square-determinant condition stated above (−1 is a square). Conversely, the total rational determinant is already a square by the odd-cycle-count test. Once the odd residue has square determinant, so does the even residue, of even dimension 60−(c+1). Both residue forms are hyperbolic, as is the bordered identity; Springer and Witt cancellation give the rational local equivalence.

## Exact finite replay

```js
const p=[1n,7n];
for(let i=2;i<59;i++)p[i]=7n*p[i-1]-p[i-2];
function part(a){let v=0;while(a%5n===0n){a/=5n;v++}return [v,Number((a%5n+5n)%5n)]}
for(let l=5;l<=59;l+=5){
 const b=p[l-2],r=Number(b%5n),inv=[0,1,3,2,4][r], [d,u]=part(BigInt(l));
 const v=[p[l-1]-b-1n,p[l-1]+b+1n].map(a=>{const [k,t]=part(2n*a);return [k,t*inv%5]});
 if(String(v)!==String([[d+1,u],[d,u]]))throw Error("cycle");
}
const n=[0,0];
function scan(left,min,c,u){
 if(!left){if(c%2){n[0]++;if(u===1||u===4)n[1]++;}return;}
 for(let l=min;l<=left;l++)scan(left-l,l,c+1,u*part(BigInt(l))[1]%5);
}
scan(59,3,0,1);
if(String(n)!=="14647,7328")throw Error("count");
```
