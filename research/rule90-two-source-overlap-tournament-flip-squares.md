# Two overlapping Sierpiński histories on four tournament vertices

This extends the [atlas's marked tilings and tetrahedral face law](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/weil-foundations.md) and uses [Rule 90 superposition](https://journals.aps.org/rmp/abstract/10.1103/RevModPhys.55.601). The two-source comparison is exact; it is not a classification of the metagraph's 1,1,1,5 tiling fibers.

## Flip-square theorem

Freeze four of the six edges of a K4 tournament and let inputs (a,b) independently reverse the other two edges from a reference. An adjacent variable pair shares a triangle: the change in its face parity is a XOR b. But **no adjacent pair supports a decoder for both a XOR b and ab from the unrooted class**. The corner census below proves this: there are eight fixed backgrounds with two classes and eight with three. In the three-class case, the only way to read both outputs would be to identify 10 with 01 while leaving 00 and 11 separate from everything else, and this never occurs.

For opposite variable edges, write the four cross orientations as a binary 2×2 matrix, pointing from the first pair to the second for each 1. **Exactly the odd-weight cross matrices give all four unrooted classes.** Equal row sums make flipping the first edge preserve the degree multiset, and equal column sums do the same for the other edge. At even weight at least one equality holds: at weight two the occupied cells share a row, share a column, or are opposite. At odd weight, permutations within the two pairs and global reversal reduce to the unique-one matrix. One explicit representative is the forward transitive order 0,1,2,3 with 02 and 13 variable. In input order 00,10,01,11 its sorted outdegrees are 0123,0222,1113,1122. These four lists identify respectively the transitive tournament, a cyclic triple plus sink, a cyclic triple plus source, and the strongly connected class. Normalize the transitive corner as 00; the strong class then exactly records the hidden 11 overlap. The XOR can also be read as the change of parity around a marked four-cycle containing both variable edges. No triangle contains both.

## Complete two-pulse overlap census

In sheared coordinates take D=1+shift. Launch two unit pulses d≥0 columns apart, in complete rows t=0,…,2^m−1, without spatial clipping. Encode their two *separate* pulse bits in the opposite-edge square. Write C_m(d) for the number of strong-tournament cells. A common cell has coordinates x,y in the two pulse frames with x−y=d and x,y both binary subsets of row index t. At each bit, there are three choices of (t_j,x_j,y_j) giving difference zero and one each giving ±1. Thus C_m(d) is the coefficient of z^d in ∏_(0≤j<m)(3+z^(2^j)+z^(−2^j)). Splitting off the lowest bit gives
```
C_0(0)=1, C_m(d)=0 for |d|≥2^m,
C_m(2r)=3 C_(m−1)(r),
C_m(2r+1)=C_(m−1)(r)+C_(m−1)(r+1).
```
Each cyclic-triple class has 3^m−C_m(d) cells. XOR has 2(3^m−C_m(d)) cells; each of the otherwise invisible overlaps is counted once by the strong class.

At fixed s=v₂(d)<m, the unique positive displacement maximizing overlap is 2^s. Its overlap is (3^m−3^s)/2 and its XOR weight is 3^m+3^s. To see this, C_m(1)=3^(m−1)+C_(m−1)(1)=(3^m−1)/2. Inductively another positive odd displacement is bounded by 2C_(m−1)(1), since neither child index is zero. Positive even displacements are bounded by 3C_(m−1)(1), also strictly smaller. This proves the global maximum at 1; pull out s zero bits by the even recurrence. In particular 2,4,8 are the first three positive even valuation maximizers, with different exact XOR counts. And C_m(3)=3^(m−1)−2 for m≥2.

These are complete histories. The [straight sibling-triangle toll calculation](https://github.com/eliottcassidy2000/math/blob/f4f136ff0ce879e9200da6ee4bf925f4b3736188/research/gilbreath-straight-rail-several-tolls-sharp-leading-mass.md) clips the histories at both endpoints. The census here is a position-independent upper bound there, not a sharp clipped maximum and not a bound on actual integer prime routes.

## Exhaustive replay: 240 flip squares and 1,022 complete-row overlaps

```js
const E=[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]];
const sig=x=>{
 const d=[0,0,0,0];
 E.forEach(([i,j],k)=>d[(x>>k&1)?j:i]++);
 return d.sort().join("");
};
for(let a=0;a<6;a++)for(let b=a+1;b<6;b++){
 const adjacent=E[a].some(v=>E[b].includes(v)), H={};
 for(let x=0;x<64;x++)if(!(x>>a&1)&&!(x>>b&1)){
  const f=[x,x^(1<<a),x^(1<<b),x^(1<<a)^(1<<b)].map(sig);
  const n=new Set(f).size; H[n]=(H[n]||0)+1;
  if(adjacent && f[0]!==f[3] && ![f[1],f[2]].some(y=>y===f[0]||y===f[3]))
   throw [a,b,x,f];
 }
 if(adjacent ? !(H[2]===8 && H[3]===8) : !(H[1]===4 && H[2]===4 && H[4]===8))
  throw [a,b,H];
}
function C(m,d){
 if(d>=2**m)return 0;
 if(m===0)return 1;
 const r=d>>1;
 return d%2 ? C(m-1,r)+C(m-1,r+1) : 3*C(m-1,r);
}
for(let m=1;m<=9;m++){
 const N=2**m,c=Array(N).fill(0);
 for(let t=0;t<N;t++){
  const sub=[];
  for(let x=t;;x=(x-1)&t){sub.push(x);if(!x)break}
  for(const x of sub)for(const y of sub)if(x>=y)c[x-y]++;
 }
 c.forEach((n,d)=>{if(n!==C(m,d))throw [m,d,n]});
}
```
