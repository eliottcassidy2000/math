# Exact classification of sign-independent Gilbreath squares at dyadic precision

The [bounded-order dyadic chamber test](https://github.com/eliottcassidy2000/math/blob/cb2dbfedfa4c241de4e771e20777820f28dc7416/research/gilbreath_dyadic_square_sign_probe_degree_20261214.md) can be replaced by a sharp input criterion at every depth and precision. It is the even-prime counterpart of the [odd-place edge classifier](https://github.com/eliottcassidy2000/math/blob/c37dde5fc03ca5d1bc0a78bd39700a23f660dc4b/research/weil_gilbreath_odd_moduli_universal_square_colors_and_edge_markers_20261214.md). The types are the same: fixed top residue data, all possible positive lifts, no assumption about which actual prime windows realize an order.

Take a nonzero increment vector and remove its maximal common factor 2^b. Denote the resulting primitive first increments by d_0,…,d_(r−1). Let A be the parity of its apex, independent of signs by Pascal. At normalized precision modulo 2^k:

- For k≤2 the square is always locked.
- For k=3 it is locked exactly when A is odd.
- For every k≥4 it is locked **iff one extreme increment is odd and all other increments vanish modulo 2^(k−2)**.

In the last case, the normalized signed apex itself, modulo 2^(k−1), belongs to one global signed pair. For the unnormalized square modulus 2^a, use k=a−2b, with the automatic cases included. If the increments are zero at the relevant precision the assertion is immediate.

## Necessity: push down one difference row

The case k=3 is the [adjacent valuation fork](https://github.com/eliottcassidy2000/math/blob/cb2dbfedfa4c241de4e771e20777820f28dc7416/research/gilbreath_dyadic_square_sign_probe_degree_20261214.md): for a primitive vector with even A, a pair of genuine comparison chambers gives residues 0 and 2 mod 4 using the integral triangular left-wall basis. Odd squares are all 1 mod 8. Thus for k≥4 a locked square must have odd A.

Put M=2^(k−2)≥4, and induct on the number r of increments. For r=1 the assertion is immediate. For r=2 the two square values can differ by exactly 4d_0d_1, so square-lock and odd A force one odd and the other zero modulo M.

For r≥3, pick arbitrary independent signs ε_i on the first increment row, and pass to the next signed increments

    e_i = ε_(i+1)d_(i+1) − ε_i d_i.

The remaining normalized apex stays odd, so e is primitive. Since all later sign assignments are feasible, the induction requires a unique odd extreme increment in e and every other e_i zero mod M. Its odd position is fixed independent of ε, since the parity of e is fixed. Call that one edge of the d-path the exceptional edge. At any other edge the identity e_i=0 mod M holds for *every* choice of the two incident signs. An odd d-coordinate cannot touch such an edge, because flipping it changes e_i by twice an odd number, nonzero mod M. Thus only the outer endpoint of the exceptional extreme edge can carry an odd d. On the remaining tail, the baseline choices force all d_i equal mod M.

Fix any later sign choices. The coefficient of the far extreme of d is ±1, since its propagation uses a unique boundary chain. With the full apex odd and that extreme even, flipping this extreme changes the square by ±4d_far times an odd number (the contribution of all the other coordinates). Since the square was locked, d_far=0 mod M. Equality on the tail forces the same for every nonexceptional increment. This completes the induction.

## Sufficiency and the first splitting bit

The unique odd extreme always has coefficient ±1. Multiply each signed read by an overall sign to make that coefficient +1. For the other increments, their coefficient parities are independent of the chosen sign chamber, because all signs disappear modulo two. Since those increments are multiples of M, all adjusted answers agree modulo 2M=2^(k−1). Their squares therefore agree modulo 2^k.

In particular, if the normalized binary apex is odd but the odd input is not confined to one extreme, modulus 16 already sees a split. If there is a unique odd extreme and the least valuation of the other increments is c≥1, the first split is at modulus 2^(c+3). A literally isolated extreme has no split. The same two-stage proof explains the contrast with the odd-prime test: at an odd place the mixed sign contrast is invertible, while here odd output, a boundary coefficient of one, and one more bit of the other increments are decisive.

## Replay

```js
const mod=(x,m)=>(x%m+m)%m;
function masks(d,m){
 let values=new Set();
 function walk(a){
  for(let z=0;z<1<<a.length;z++){
   const b=a.map((v,i)=>mod(((z>>i)&1)?v:-v,m));
   if(b.length===1)values.add(b[0]*b[0]%m);
   else walk(b.slice(1).map((v,i)=>v-b[i]));
  }
 }walk(d);return values.size===1;
}
function expect(d,k){
 let A=0;for(let i=0;i<d.length;i++)if((i&(d.length-1))===i)A^=d[i]&1;
 if(k<=2)return true;if(k===3)return !!A;
 return [0,d.length-1].some(e=>(d[e]&1)&&d.every((v,i)=>i===e||v%2**(k-2)===0));
}
let checks=0;
for(const [n,k,tries] of [[1,4,4],[2,4,16],[3,4,64],[4,4,256],[4,5,1200],[4,6,1100],[5,4,100],[5,7,45],[5,3,32]]){
 const B=2**(Math.max(1,k-2)), N=B**n;
 for(let i=0;i<tries;i++){
  let x=tries===N?i:(i*3607+5)%N, d=[];
  for(let j=0;j<n;j++){d.push(x%B);x=Math.floor(x/B);}
  if(!d.some(y=>y&1))continue;
  if(masks(d,2**k)!==expect(d,k))throw Error([d,k]);checks++;
 }
}

if(checks<2000)throw Error(checks);
```

This replaces a chamber scan by a valuation test on the same depth window. It is not a probabilistic estimate for actual prime inputs, and no longest parity or odd-divisibility run bound follows.
