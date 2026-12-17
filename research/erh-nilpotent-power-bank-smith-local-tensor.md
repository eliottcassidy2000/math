# The integral divisor-power bank of a nilpotent group factors by prime

Let G be finite nilpotent, N its exponent, and B_G the integer matrix whose rows d|N and columns e|N count elements g with ord(g^d)=e. For each Sylow subgroup G_p form the analogous matrix B_p (the [adjacent-height theorem](https://github.com/eliottcassidy2000/math/blob/13ab39f5e330cd781245e5fd28accf2e1b365111/research/erh-adjacent-height-abelian-power-bank-exact-smith.md) gives explicit examples). Then B_G is exactly the Kronecker product of the B_p after CRT indexing. If the invariant factors of B_p are d_(p,i), the global ones can be read by this rule:

1. For each **integral auxiliary prime** ℓ dividing any of the local invariant factors, form all sums Σ_p v_ℓ(d_(p,i_p)), one for each tuple of local indices.
2. Sort that list separately for each ℓ, in nondecreasing order.
3. Multiply powers of ℓ down the sorted lists, one position at a time.

Thus the valuation distribution at each ℓ is an additive convolution of the local distributions; it is generally wrong to sort one list of the raw products as integers.

## Proof

The direct product decomposition G=∏G_p carries a divisor d to its valuations. For each local element, all factors of d coprime to p are unit powers and preserve the order of the p-power result. A global output has order e precisely when the local outputs have its specified p-primary orders. Counting gives the tensor identity, without any independence premise about Artin data. Tensoring the two unimodular changes of basis that diagonalize each B_p still gives integer unimodular changes (their tensor inverses are integral). The resulting diagonal entries are all tuplewise products of d_(p,i_p). The determinantal divisor of a diagonal matrix at any prime ℓ is the product of its smallest valuations there. This proves the rule. In particular, the smallest-factor test modulo ℓ is multiplicative, and nullity can be computed from rank products without building the full bank. The [marked Newton/Smith atlas](https://github.com/eliottcassidy2000/math/commit/c32339b42f1c827212b5e5b6be84154a300d83fd) is pertinent: tensoring preserves the local filtration but the sorted invariant factors must use the same global slots.

## Example with a genuine reorder

For G=C₈²×C₄×C₃, the local 2-group list is (1,256,256,27648). The C₃ list is (1,6): its raw matrix is [[1,2],[3,0]]. The tuplewise products are (1,6,256,1536,256,1536,27648,165888). Their independently sorted 2-adic exponents are (0,1,8,8,9,9,10,11), and their sorted 3-adic exponents are (0,0,0,1,1,1,3,4). Combining gives (1,2,256,768,1536,1536,27648,165888); the exponent arithmetic is checked below.

```js
const a=[1,256,256,27648],b=[1,6],v=(x,p)=>{let j=0;while(x%p===0){x/=p;j++;}return j;};
const q=a.flatMap(x=>b.map(y=>x*y));
const l=[2,3].map(p=>q.map(x=>v(x,p)).sort((a,b)=>a-b));
console.log(q,l,l[0].map((t,i)=>2**t*3**l[1][i]));
```

This is an integral power-count result, not a claim about Artin zeros.
