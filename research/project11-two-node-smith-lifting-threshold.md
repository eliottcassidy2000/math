# A logarithmic lifting threshold for the raw two-node Smith spectrum

For the [two-node rectangle in Hadamard's Ferrers calculation](https://github.com/eliottcassidy2000/math/blob/552e5230a1e853b44e4a3603e829d475e5b844e4/research/project11-ferrers-integral-two-node-smith.md), the large residue-characteristic assumption can be replaced by a **logarithmic separation threshold**. This gives the entire Smith spectrum including the binomial corrections, not just the largest digit loss as in [Gauss's inverse-row theorem](https://github.com/eliottcassidy2000/absolute-shtuka/blob/main/sources/confluent-ferrers-exact-integral-precision.md). It applies to each raw colliding rectangle supplied by the appropriate Ferrers slices, not to an unmarked or hypothetical source change of charts.

Let the node at zero supply r Hasse jets, the node δ supply s≤r jets, and the remaining consecutive degrees after clearing the r unit pivots be r,...,r+n−1. Put a=v(δ), and let p be the residue characteristic of the characteristic-zero DVR. Reverse the s jet row orders and write the residual matrix as

    M_(i,j) = δ^(r−s+1+i+j) B_(i,j),
    B_(i,j) = binom(r+j,s−1−i),       0≤i<s, 0≤j<n.

Let b_k=v(det B_[0,k)×[0,k)), b_0=0. A sufficient separation threshold is

    a ≥ v(p) floor(log_p(r+max(s,n)−1)).

The nonzero raw residual Smith valuations are then the multiset (sort if needed)

    a(r−s+1+2k)+b_(k+1)−b_k,   0≤k<min(s,n).

The determinant values b_k are computed by the single factorial product in Hadamard's proof. Thus the threshold is logarithmic in the rectangle dimensions, even when the total corner carry b_k is much bigger. If the residue characteristic exceeds the displayed integer bound, the denominator guard vanishes and the earlier odd arithmetic progression is recovered. The r cleared unit factors are separate.

## Proof by two integral triangular factors

All leading square minors of B are nonzero. Write its rectangular elimination as B=LDU, with unit lower and upper factors and the rectangular diagonal of leading-minor ratios. The formulas for a strict entry of either factor are the corresponding leading-border determinant divided by the leading square determinant. In zero-based indices they are

    L_(i,k) = binom(i,k) (s−1−k)!/(s−1−i)!
                          · (r−s+1+2k)!/(r−s+1+k+i)!      (i>k);
    U_(k,j) = binom(j,k) (r+j)!/(r+k)!
                          · (r−s+1+2k)!/(r−s+1+k+j)!      (j>k).

For L, fix the columns 0,...,k. From row i factor 1/[(s−1−i)! (r−s+1+k+i)!] and from column j factor (r+j)!. The remaining polynomials in r−s+1+k+i are monic falling factorials of degrees k−j, giving a Vandermonde. Replacing the last row index k by i changes the Vandermonde by binom(i,k) and gives the row factorial ratio above. For U fix rows 0,...,k, factor 1/(s−1−i)! from row i and (r+j)!/(r−s+1+k+j)! from column j; the remaining falling factorials in r−s+1+k+j have degrees k−i. The same replacement gives binom(j,k). The reversed polynomial orders only affect an overall sign which cancels in the ratio. These bordered ratios are ordinary elimination identities over the fraction field.

Now conjugate L by the row diagonal δ^i and U by the inverse column diagonal δ^j. Strict entries become δ^(i−k)L_(i,k) and δ^(j−k)U_(k,j). In either displayed ratio the only possibly nonintegral part is the product of exactly i−k or j−k consecutive positive integers in the denominator (the other factorial ratio and the binomial are integers). Each such factor is at most r+max(s,n)−1. The asserted threshold therefore makes both conjugated factors integral unitriangular and invertible over the DVR. The remaining diagonal entries have precisely the displayed valuations; this proves the full raw Smith list without rescaling any physical read by a nonunit.

For an individual rectangle a tighter guard is the maximum of zero and all ceil(−v(L_(i,k))/(i−k)), ceil(−v(U_(k,j))/(j−k)) over these explicit entries. That is necessary and sufficient for **these particular triangular factors** to be integral; it is not claimed necessary for some other integral diagonalization to give the same spectrum. In repeated Ferrers cuts use the theorem after the slice decomposition only; reversing a derivative axis by itself does not preserve an arbitrary staircase's downward closure.

## Border replay

```js
const b=(n,k)=>{if(k>n)return 0n;let z=1n;for(let j=1;j<=k;j++)z=z*BigInt(n-j+1)/BigInt(j);return z;};
const g=(a,b)=>{while(b){[a,b]=[b,a%b];}return a<0n?-a:a};
const D=M=>M.length===0?1n:M[0].reduce((s,c,j)=>s+BigInt(j%2?-1:1)*c*D(M.slice(1).map(row=>row.filter((_,k)=>k!==j))),0n);
function f(n){let t=1n;for(let i=2;i<=n;i++)t*=BigInt(i);return t;}
let runs=0;
for(let r=1;r<=5;r++)for(let s=1;s<=r;s++)for(let n=1;n<=5;n++)for(let k=0;k<Math.min(s,n);k++){
 const seq=Array.from({length:k+1},(_,j)=>j), corner=D(seq.map(i=>seq.map(j=>b(r+j,s-1-i))));
 for(let i=k+1;i<s;i++){
  const A=D([...seq.slice(0,-1),i].map(u=>seq.map(v=>b(r+v,s-1-u))));
  const X=f(s-1-k)*f(r-s+1+2*k)*b(i,k),Y=f(s-1-i)*f(r-s+1+k+i);
  if(A*Y!==corner*X)throw Error([r,s,n,k,i,'L']);runs++;
 }
 for(let j=k+1;j<n;j++){
  const A=D(seq.map(u=>[...seq.slice(0,-1),j].map(v=>b(r+v,s-1-u))));
  const X=f(r+j)*f(r-s+1+2*k)*b(j,k),Y=f(r+k)*f(r-s+1+k+j);
  if(A*Y!==corner*X)throw Error([r,s,n,k,j,'U']);runs++;
 }
}
if(runs!==385)throw Error(String(runs));
console.log(runs);
```
