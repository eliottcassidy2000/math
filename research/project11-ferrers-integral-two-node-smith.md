# Integral Ferrers packets: the first confluent collision

The [Ferrers field-rank note](https://github.com/eliottcassidy2000/absolute-shtuka/blob/bfc7ad1f38045594ec91cdf5cd5a847f7bcc51e4/sources/heraclitus-project11-ferrers-confluent-rank-and-diagonal-charts-20261215.md) retains a named additive Witt chart and computes exact rank over a field. Here the supplied chart is instead over a DVR. Two distinct integral nodes can collide on reduction, so the field rank alone has no integral analogue by just counting diagonals.

## A two-node rectangle

Translate the first node to 0 and call the other δ, with v(δ)=a≥1. Read its r Hasse jets at 0 and the first s jets at δ, with r≥s. Allow the initial interval of input degrees 0,…,u−1. If u≤r then the rank is u and all nonzero Smith factors are units. Otherwise take the r units from the first node, and write n=u−r. The remaining rectangle is

    M[j,k] = binom(r+k,j) δ^(r+k−j),    0≤j<s, 0≤k<n.

For residue characteristic p>r+s−1 (or zero), the Smith valuations of its min(s,n) nonzero factors are exactly

    a(r−s+1), a(r−s+3), …, a(r−s+2 min(s,n)−1).

For a t-minor the exponent of δ is the sum of its column degrees minus the sum of its row orders, separately from the integer binomial determinant. The smallest possible exponent is t(r−s+t), attained by the first t columns and last t rows. Writing b=s−t, that corner binomial determinant is

    det [binom(r+i,b+j)]_(0≤i,j<t)
      = Π_(0≤i<t) ((r+i)! i!)/((r−b+i)! (b+i)!).

To see the product, factor (r+i)!/(r−b+i)! out of row i and 1/(b+j)! from column j. The remaining columns are the monic degree-j falling factorials in r−b+i, so their determinant is a Vandermonde on t consecutive integers. Every factorial argument is below p, hence the corner is a unit. Consecutive determinantal ideals give the stated individual factors. This is not the list of diagonal entries of the Newton matrix.

**The first small-prime correction is exact.** For r=s=2 and u=4, the hidden matrix is `[[δ²,δ³],[2δ,3δ²]]`. At p=2 the valuations are a+min(a,v(2)) and 3a−min(a,v(2)), from the minimum entry valuation and determinant δ⁴. At odd p they are a and 3a. Thus the same field rank and the same distance between the marked nodes can leave two different integral precision profiles. For example δ=4 over Z₂ gives valuations (3,5), not the Newton diagonal (4,4).

## Exact decomposition of the Ferrers packet

Keep the read downset D and monomial downset U of the field theorem. Require that on every axis apart from one, each *unequal* pair of marked nodes has unit difference (exact repetitions are fine). On such an axis the univariate Newton jet matrix is lower triangular with unit diagonal. Change all polynomial columns to the tensor Newton basis (unimodular on U). Then apply the inverse of each good axis's lower triangular jet matrix to the rows in that axis. Downward closure of D guarantees that every row used by a triangular inverse is present. This makes each good axis a Kronecker delta on the common marked indices. Thus the original integral matrix is a direct sum, up to empty/zero rows or columns, of the remaining one-axis matrices for the slice lengths of U and D at each common index on the good axes. A direct sum collects the valuation lists, then sorts them. Prefixes ending at the first bad-axis node just have units; other slices use the two-node formula where the stated hypotheses hold.

This glues the integral result without assuming a product rectangle. Replacing a slice by its total rank loses the Smith multiset; replacing the original comparison by the sum of independent chart counts need not preserve even the slice sizes. At precision H, a Smith factor of valuation ν contributes max(0,H−ν) units to the log-order of the image in residue-field units for a finite residue field. This prices the same supplied Hasse packet across precision, not an identification of a source integral Witt lift. The source edges [M28137](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M28137.lean#L194-L209) and [M44118](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M44118.lean#L242-L269) concern translating and naming the coefficient reads; the integral collision model introduces additional arithmetic assumptions on the chart.

## Exact replay
```js
const b=(n,k)=>{if(k>n)return 0n;let z=1n;for(let j=1;j<=k;j++)z=z*BigInt(n-j+1)/BigInt(j);return z;};
const choose=(n,k)=>{const out=[];function rec(a,lo){if(a.length===k){out.push(a);return;}for(let j=lo;j<n;j++)rec([...a,j],j+1);}rec([],0);return out;};
const det=M=>M.length===0?1n:M[0].reduce((s,c,j)=>s+BigInt(j%2?-1:1)*c*det(M.slice(1).map(row=>row.filter((_,k)=>k!==j))),0n);
const val=(x,p)=>{if(!x)return Infinity;let v=0;while(x%p===0n){x/=p;v++;}return v;};
let tests=0;for(let r=1;r<=4;r++)for(let s=1;s<=r;s++)for(let n=1;n<=4;n++)for(let a=1;a<=2;a++)for(let t=1;t<=Math.min(s,n);t++){let v=Infinity,p=11n;for(const I of choose(s,t))for(const J of choose(n,t))v=Math.min(v,val(det(I.map(i=>J.map(j=>b(r+j,i)*p**BigInt(a*(r+j-i))))),p));if(v!==a*t*(r-s+t))throw Error([s,r,n,a,t,v]);tests++;}
console.log({tests});
```
