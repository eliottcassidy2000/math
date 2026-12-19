# Hamming stars give arbitrarily high-order Frobenius compatibility obstructions

The [five-coordinate split order](https://github.com/eliottcassidy2000/math/blob/9e35239fee422316603b6c6b95cfa0f1a7f11efc/research/split-frobenius-pairwise-compatible-no-triple-five-coordinates.md) has lifts compatible in pairs but not as a triple. In the same split integral-order model, with only two blocks per prime, compatibility can be obstructed at arbitrarily high orders.

Let C be a subset of the k-cube, with distinct nonconstant coordinate bipartitions. Choose k distinct primes p_i. The order is the subring of Z^C in which coordinates of elements in each i-block agree modulo p_i. A lift at p_i selects a representative of each i-block and must preserve **every** other partition, whether or not we request its lift to commute. This is the [split-order selector dictionary](https://github.com/eliottcassidy2000/math/blob/052be3eb96121886b9d70e56c9839a8bfd7be683/research/erdos-split-frobenius-congruence-orders-choice-obstruction.md).

**Star criterion.** For a nonempty set S of prime indices, commuting lifts on this same full order exist exactly when C contains a vertex x and all its neighbors x⊕e_i for i in S.
- The two representatives of a valid i-selector must agree in every bit j≠i. If they disagreed in j, preservation of the j-partition would force the input i-bit to be determined by the j-bit (the output j-bit would distinguish the two i-blocks), making the two bipartitions identical. Conversely, an i-edge specifies a valid selector by sending each i-block to its endpoint.
- For two distinct directions, composition of the selectors is constant: the two image points of the inner selector have the same bit in the outer direction. If the selectors commute, that constant point is fixed by both. If the whole family commutes, every further selector fixes it too, since commuting with a constant map fixes its value. Each selector's image therefore contains that common center and its opposite endpoint in the direction of the selector. For a singleton family choose either endpoint. Conversely the selectors from a common star commute, since either composition at distinct indices is constant at the center.

**High-order examples.** Suppose k>=3 admits k binary length-k codewords of pairwise Hamming distance at least four. For each i choose one codeword c_i and keep only the partial star formed by c_i and all its neighbors except c_i⊕e_i. Take C to be the union of these k partial stars. There are no edges between partial stars, since points in them can reduce center distances by at most two. Within a partial star no two leaves are adjacent. Thus no center supports all k directions, while any proper subset S is supported at c_i for some omitted i. All coordinate bipartitions are nonconstant and distinct because each direction occurs on an edge. This gives a split order on k² coordinates for which every proper subfamily of the k prime lifts can be made commuting, while the whole family cannot. Primes not among the marked p_i admit the identity lift and do not affect the example.

An explicit supply of centers is obtained by taking the k distinct binary encodings of 0,...,k−1, repeating each digit four times and padding with zeros to length k. This works when 4 ceil(log2 k)<=k, in particular for k=16 and all k>=20. No minimum coordinate count is claimed.

```js
for(const k of [16,20,24,32,100]){
 const C=new Set(), flip=(x,j)=>x^(1n<<BigInt(j));
 for(let i=0;i<k;i++){
  const x=BigInt(i.toString(2).split("").map(c=>c.repeat(4)).join("").replace(/^/,"0b"));
  C.add(x);for(let j=0;j<k;j++)if(j!==i)C.add(flip(x,j));
 }
 if(C.size!==k*k)throw Error("overlap");
 const omitted=new Set();
 for(const x of C){
  const miss=[];for(let j=0;j<k;j++)if(!C.has(flip(x,j)))miss.push(j);
  if(!miss.length)throw Error("full star");
  if(miss.length===1)omitted.add(miss[0]);
 }
 if(omitted.size!==k)throw Error("proper subfamilies");
}
```

This is a finite gluing obstruction on an order with rational factors, not a repair of arithmetic descent or an obstruction to all notions of shtuka.
