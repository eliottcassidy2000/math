# Sharp early two-source-hole budgets for Pascal diagnostics

The [source-hole versus output-erasure distinction](https://github.com/eliottcassidy2000/abstract-structures/blob/7b53b9426220c551cee53b50358762c8b045edd2/abstract-concepts/pascal-diagnostic-source-holes-vs-channel-erasures.md) becomes more expensive with two holes. At depth N, labels a_0,…,a_N lie in F₂^m. Every translate j+submask(r), after erasing at most two positions, must have nonzero label XOR whenever the surviving set is nonempty. The exact noiseless channel costs in the first three nontrivial ranges are:

- **4** for 3≤N≤6.
- **5** for 7≤N≤13.
- **6** for 14≤N≤19.

The first and second boundaries have different proofs: depth seven has a quotient obstruction, while the exclusion at depth 14 is a finite symmetry-reduced search.

## Eight consecutive sources force a fifth channel

At N=7 any pair of positions at distance at most six must have different labels. Distances 1,2,4 give two-cell tests. Distances 3,5,6 are sums of two such powers; use the corresponding four-cell test and erase the two middle positions. Thus only labels at 0 and 7 can coincide. Let T be the XOR of all eight labels. It is nonzero. Every distinct label avoids {0,T}; two distinct labels cannot differ by T, because that would make the eight-cell read vanish after deleting those two sites. In four dimensions there are just seven usable cosets modulo <T>. If all eight labels differ this is impossible. Otherwise the common endpoint label and the six interior labels occupy exactly the seven nonzero cosets of a three-dimensional quotient. Their sum there is zero, but the repeated endpoint cancels out of the total and therefore has to be the zero coset. Contradiction. Four dimensions are necessary at N=3 by the independent four-cell stencil, and a depth-six witness extends that upper bound.

## General growth and noisy channels

For N≥2^s−1 and s≥2 take the full 2^s-cell support. Within it choose the middle c=2^(s−1) and all c±2^i, 0≤i≤s−2. Every pair can be retained in a two- or four-cell test. For addresses on the same side of c use the two corresponding power-of-two offsets from c, or reflect about c; for opposite sides use a four-cell test from c−2^i to c+2^j (equal powers give a two-cell test). All these tests fit into the full interval. Thus the 2s−1 labels are distinct, and the full XOR T and the two-hole reads force them into distinct usable cosets modulo <T>. This improves the lower bound to **m≥ceil(log₂(4s))**.

If every permissible read must have Hamming weight at least D, then the 4s strings {0,T} together with a and a+T for those 2s−1 labels form a binary code of distance at least D. Their pairwise differences are precisely kinds of permissible single, pair, full, one-hole, and two-hole reads. So any binary code-length bound for size 4s and distance D applies. This is not a claim that the code bound is always attainable as a Pascal labeling.

## Exact witnesses and exclusion replay

Witnesses, written as integer bit masks:
```
 N=6,  m=4: [14,2,3,11,5,10,12]
 N=13, m=5: [1,2,4,8,7,16,21,22,9,19,10,11,5,6]
 N=19, m=6: [1,2,4,8,7,9,10,16,32,62,29,43,58,28,33,39,45,56,19,47]
```
Generate every support minus at most two sites. Store each nonempty condition at its highest address: its other addresses' XOR forbids one label for that address. When assigning labels from left to right, if the earlier labels span the first r coordinates, a new independent choice can be put at the next basis vector by a linear automorphism fixing earlier labels. Thus enumerate all nonzero vectors in the existing span plus at most one new basis vector at each branch. This covers all labelings up to gauge, not just a prescribed periodic family.

```js
function test(N,m,given) {
 const H=Array.from({length:N+1},()=>new Set());
 for(let r=0;r<=N;r++)for(let j=0;j<=N-r;j++){
  const S=[];for(let t=0;t<=r;t++)if((t&r)===t)S.push(j+t);
  for(let a=-1;a<S.length;a++)for(let b=-1;b<(a<0?0:a);b++){
   const R=S.filter((_,i)=>i!==a&&i!==b);
   if(R.length)H[R.at(-1)].add(R.slice(0,-1).reduce((z,i)=>z|(1<<i),0));
  }
 }
 let A=[],nodes=0;
 function visit(i,r){
  nodes++;if(i>N)return true;
  const forbid=new Uint8Array(1<<m);
  for(let code of H[i]){
   let x=0;while(code){let bit=code&-code; code^=bit; x^=A[31-Math.clz32(bit)];}
   forbid[x]=1;
  }
  const options=given?[given[i]]:Array.from({length:Math.min(1<<r,(1<<m)-1)},(_,k)=>k+1);
  for(let x of options)if(x>0&&x<(1<<m)&&!forbid[x]){
   A[i]=x;if(visit(i+1,r+Number(x===(1<<r))))return true;
  }
  return false;
 }
 return {possible:visit(0,0),nodes};
}
```
The exclusion test at (N,m)=(14,5) visits 16,301 nodes and has no completion; the three witnesses pass all their tests. Restriction to a shorter prefix preserves validity, so these checks and the dimension-four obstruction give the full table. The masks protect synthetic Lucas reads, not the actual distribution of odd prime gaps.
