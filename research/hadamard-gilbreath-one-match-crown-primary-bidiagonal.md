# The missing primary Smith factors for one-match crown counts

For the representative-prefix inventory count, allow at most one same-color pairing in K sites with m>=3 colors. [The split-line formula](https://github.com/eliottcassidy2000/math/blob/6db655bc2cddbc11b5cf2b317235b6b54282dc35/research/erdos-gilbreath-crown-near-inventory-count-primary-law.md) computes all p-primary Smith factors when p does not divide m and only the rank when p divides m. Here is an exact primary formula for the latter primes, without constructing the inventory-sized matrix.

Work over Z_p, p dividing m. Put A=J−I, where J is the all-ones matrix. It is invertible because m−1 is a p-unit. On degree-K symmetric tensors the constant-plus-linear substitution of A+zI, after an invertible factor, is I+dSym^K(A^(-1)). Since A^(-1)=−I+J/(m−1), this is p-integrally equivalent to
     
    (m−1)(1−K) I + dSym^K(J).

Use an integral local basis x=all-ones, y=e_m and z_i=e_i−e_m for 1<=i<=m−2. The missing standard basis vector e_(m−1) is supplied with coefficient one by x, so the basis is unimodular. We have Jx=m x, Jy=x, Jz_i=0. In polynomial coordinates the differentiated operator is therefore m x*partial_x + x*partial_y. The representative-prefix matrix may be represented on the dual of orbit sums; equivalently take the polynomial action and transpose, which does not affect Smith factors.

Fix a z-monomial of degree r, with multiplicity binomial(r+m−3,m−3), and write n=K−r. On x^(n−b)y^b the block is bidiagonal, with diagonal
     
    d_b=(m−1)(1−K)+m(n−b),     b=0,...,n,

and superdiagonal 1,2,...,n. To compute the Smith valuations, take the path of alternating edge weights
     
    v_p(d_0), v_p(1), v_p(d_1), ..., v_p(n), v_p(d_n).

Let L_j be the minimum sum of weights of j nonadjacent edges (zero entries have infinite weight). The finite Smith valuations are L_j−L_(j−1), and the remaining slots are zero invariant factors. Every nonzero minor of the bidiagonal block has exactly one matching in its determinant: two distinct matchings on the same rows and columns would give an alternating cycle, but the support is a path. Thus there is no cancellation, and this path matching calculation is exact. The usual two-term independent-edge dynamic program takes O(K²) per block. Together with the split-line formula it determines all primes for one-match counts.

Example: m=3, K=7, p=3 has 21 units, eight factors with valuation 1, one with valuation 3, two with valuation 4, and four zero invariants. At K=8 all 45 factors are 3-units. This refines the field-rank result rather than changing the crown support law.

```js
function smith(m,K,p){
function vp(n){if(n===0)return Infinity;n=Math.abs(n);let v=0;while(n%p===0){n/=p;v++;}return v;}
let all={};for(let r=0;r<=K;r++){
const n=K-r,vals=[];
for(let b=0;b<=n;b++){vals.push(vp((m-1)*(1-K)+m*(n-b)));if(b<n)vals.push(vp(b+1));}
let prev=Array(n+2).fill(Infinity),cur=prev.slice();prev[0]=cur[0]=0;
for(let w of vals){const nxt=cur.map((v,i)=>i===0?0:Math.min(v,prev[i-1]+w));prev=cur;cur=nxt;}
let mult=1;for(let j=1;j<=m-3;j++)mult=mult*(r+j)/j;
for(let i=1;i<=n+1;i++){let w=cur[i]===Infinity?"zero":cur[i]-cur[i-1];all[w]=(all[w]??0)+mult;}
}return all;}
if(JSON.stringify(smith(3,7,3))!=='{"0":21,"1":8,"3":1,"4":2,"zero":4}')throw Error("K=7");
if(JSON.stringify(smith(3,8,3))!=='{"0":45}')throw Error("K=8");
```
