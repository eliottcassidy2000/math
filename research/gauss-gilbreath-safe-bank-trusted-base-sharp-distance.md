# The full safe Pascal bank corrects marked scan faults after its base is trusted

[Weil's thinning theorem](https://github.com/eliottcassidy2000/math/blob/e322bae8ce98be514147c6b6f288a547a52bc164/research/weil-gilbreath-pruned-high-band-bank-rank-and-unique-thinning.md) removes the higher starts from the clean zero test. Those starts are not redundant against faults. Here is the exact distance gained by keeping them, with the weight-k high-block base reports trusted. This is a finite parity code for the auxiliary tape, not a statement about prime gaps.

Let L=2^b, b≥1. In one lane of length l=L or L−1, first trust the starts Lu of weight-k high parts. Their triangular reads fix the first l monomial coordinates in those blocks. In the other nonempty blocks (even high part of weight k−1), the starts are v=1,2,4,…,L/2 measured inside the block. Any part carried out of such a block is in the trusted portion of a weight-k block, so subtract its known contribution. The only varying monomial coordinates are y_1,…,y_(L−1) in each of these independent blocks. Distinct blocks have disjoint report labels. All vectors on these monomial coordinates are possible, since distinct powers of t are independent linear functionals. Inside a block the remaining transcript is

    R(v,j) = XOR over h⊆j of y_(v+h),  0≤j<l,

where h⊆j is binary submask and y_s=0 for s≥L. This is expansion of t^v z^j=t^v(1+t)^j.

**Sharp distance:** 2b at l=L and b at l=L−1, provided a nonempty varying block exists. Hence a full L-scan lane corrects b−1 arbitrary wrong non-base reports or 2b−1 erasures. At L−1 scans the corresponding budgets are floor((b−1)/2) and b−1. For mixed lanes use the smaller active distance. This is a code-distance guarantee conditional on the base, not protection against base corruption.

*Proof.* The full vector of each band's reads has even Hamming weight, since each submask h<L−1 occurs in an even number of j; the top coordinate y_(v+L−1) vanishes. For the induction write L=2M. In each v<M band, XOR the two scan halves. Their difference equals the smaller bank applied to the tail y_(M+1),…,y_(2M−1), by separating whether the high bit belongs to h. If the tail is nonzero the lower-start bands cost at least 2(b−1) by induction. The v=M band costs at least two more: its transform is injective on the tail and has even parity. If the tail vanishes but y_M is one, that last band is a constant-one vector of length L≥2b. If both vanish, the smaller bank on the nonzero lower prefix is duplicated, costing at least 4(b−1)≥2b when b≥2. The base b=1 is a repetition pair. The sole coordinate y_(L−1)=1 attains 2b because L−1−v has b−1 set bits for every marked v. Removing j=L−1 leaves at least half of each nonzero band's even weight and deletes exactly one of the witness's two hits in every band. This gives b exactly.

For q=8, k=3, L=4, P=256 and 769 consecutive scans, trust the 20 base bands. The other 20 bands collectively have distance **4**: one wrong non-base report or three erasures can be corrected (distance criterion, with exact block lookup if desired). Keeping only the lower start in every varying block, as in the 30-band clean bank, gives distance **2** with the same 20 trusted bases: each full-lane single-start code is the even-parity code of length L by invertibility of the Boolean transform. If the bases are not trusted the full code itself has distance **1**: take a single highest private coordinate of a weight-k block, only read by that block's final scan. Thus the omitted bands protect the named internal reports, not the base anchors. For this full-width example there are 2560 varying blocks; these checks stay local and independent.

## Exact finite replay (Node.js)

Exhaustive enumeration through b=4, independently checking both lengths.
```js
const pop=x=>{let n=0;while(x){x&=x-1;n++}return n};
for(let b=1;b<=4;b++){
 const L=1<<b,A=[];
 for(let v=1;v<L;v<<=1){
  const rows=[];
  for(let j=0;j<L;j++){
   let r=0;for(let h=j;;h=(h-1)&j){if(v+h<L)r^=1<<(v+h-1);if(!h)break}rows.push(r);
  }A.push(rows);
 }
 let m=Infinity,n=Infinity;
 for(let y=1;y<1<<(L-1);y++){
  let w=0,t=0;for(const a of A)for(let j=0;j<L;j++){const x=pop(a[j]&y)&1;w+=x;if(j<L-1)t+=x}
  m=Math.min(m,w);n=Math.min(n,t);
 }
 if(m!==2*b||n!==b)throw Error([b,m,n]);
 console.log(b,L,m,n);
}
```
