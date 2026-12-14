# Reordering the same fold drivers can separate zero-basin dimensions by almost one

[Original six-versus-four branch count](https://github.com/eliottcassidy2000/math/commit/b197038cb52f2c210e62c67cda80469054ff5b56) · [Base-eight digit atlas](https://github.com/eliottcassidy2000/abstract-structures/commit/3083c0d04227e83e2c27f91e4823583573842a83) · [Connected top-band criterion](https://github.com/eliottcassidy2000/math/commit/92cf495a2599e8e69522e9c91bf9a4938d90e092).

There are orders of the same positive integer driver multiset whose connected top zero bands are both singletons, but whose scaled zero basins have Hausdorff dimensions arbitrarily close to 1 and 0 respectively. This achieves the largest possible separation in the limit. The construction uses exactly one missing positive digit on the dense side.

## A doubling principle for any odd-charge block

Let F be the composition of a finite block of nonnegative integer folds and Q its total charge. On each open unit interval F is affine with slope +1 or −1 and integer intercept: inductively a possible new fold point requires an integer input coordinate. All zero preimages are integers, and at an integer input x their parity is x≡Q mod 2. For odd Q, every zero preimage z is positive. Nonnegativity and the unit slopes force F(z±y)=y for 0<y<1. Conversely a point with such a small positive output must sit in a unit interval adjoining a zero. Thus if Z is the set of zero preimages, the exact inverse bank at 0<y<1 is {z±y:z in Z}. The branches are distinct because the zero roots all have odd parity.

For any such block put B=Q+1, and repeat copies scaled by B^j, larger scales first. Before taking inverse branches at scale B^j, the smaller-scale integer outputs are positive and at most B^j−1, their total charge. Therefore their scaled values sit strictly in (0,1). The resulting positive zero set after k blocks is precisely the positive half of the signed digit sum with digits ±Z in base B. For disjointness, at the highest differing place a difference of at least 2B^j outweighs the sum of smaller contributions, which is at most 2(B^j−1). Its count is |Z|(2|Z|)^(k−1). With normalization by B^k the limit support has dimension log_B(2|Z|). The signed digit cylinders have disjoint interiors and length 2B^(−k), so their uniform masses prove the lower bound by the mass distribution estimate; their count gives the upper bound. Keeping only the positive first digit does not change that dimension.

## One explicit multiset, two extreme orders

For r≥3 take the rich block
```
(2^(r−1), 2^(r−2), …, 4, 2, 3, 2)
```
and put the same multiset in ascending order for the sparse block. Write N=2^r. Its charge is Q=N+3 and hence B=N+4. The descending powers alone map all integers in [0,N] to [0,2], preserving parity, by successively halving the ceiling. Above N their return is x−(N−2), since every fold is taken on its upper branch there. The tail (3,2) has zero preimages 1 and 5. Thus the rich block has exactly
```
Z_rich = {1,3,5,…,N−1} union {N+3}.
```
In ascending order the only zero preimage is Q: the first backwards step reaches the unique largest driver; every earlier driver is strictly smaller, so from that point only the plus branch is legal. Therefore Z_sparse={Q}.

Both blocks, and both repeated scale words, have a singleton connected top band. The last positive driver e is at least two; an input two below total charge follows the subtracting branch through all earlier folds, arrives at e−2, and exits with 2 rather than zero. Full charge itself is a zero. Thus the adjacent parity point just below it is missing irrespective of the rich disconnected bank.

The exact paired limiting dimensions are consequently
```
log_(N+4)(N+2)    versus    log_(N+4)(2),
```
tending to 1 and 0 as r grows. For k blocks the count ratio is (N/2+1)^k. This refines the base-eight comparison by keeping the top band fixed while making the dimension gap arbitrarily large. The whole result is in the supplied fold-word model, not in a consecutive-prime array.

**Replay:** exact positive root comparisons for 38 multi-scale instances; the general dimension and all-scale count follow by the proof.
```js
const inv=(w)=>{let S=new Set([0]);for(let i=w.length-1;i>=0;i--){const T=new Set;for(const x of S){T.add(w[i]+x);if(x<=w[i])T.add(w[i]-x);}S=T;}return S;};
let checks=0;
for(let r=3;r<=10;r++){
 const N=2**r,Q=N+3,B=Q+1;
 const a=Array.from({length:r-1},(_,i)=>2**(r-1-i)).concat(3,2), b=a.slice().sort((x,y)=>x-y);
 const D=Array.from({length:N/2},(_,i)=>2*i+1).concat(Q), A=inv(a);
 if(A.size!==D.length||D.some(x=>!A.has(x)))throw Error('rich roots');
 if(inv(b).size!==1||!inv(b).has(Q))throw Error('ascending roots');
 for(let k=1;k<=(r<=5?3:2);k++)for(const [w,c] of [[a,D.length],[b,1]]){
  const V=Array.from({length:k},(_,j)=>w.map(e=>e*B**(k-1-j))).flat();
  const Z=inv(V);
  if(Z.size!==c*(2*c)**(k-1)||!Z.has(B**k-1)||Z.has(B**k-3))throw Error('scales');
  checks++;
 }
}
console.log(checks);
```
