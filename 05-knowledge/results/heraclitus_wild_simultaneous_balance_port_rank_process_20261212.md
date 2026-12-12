# Simultaneous balance ports: an exact filtered rank process

[Fermat's one-port law](./fermat_wild_twin_balance_port_jordan_rank_law_20261212.md) decides the next-digit loss from the length of the zero-chain selected by a mark. Several simultaneous marks cannot be priced by adding their one-at-a-time losses. Here is a formula for their combined effect and its distribution. The [necklace tree-count archive draw](https://github.com/eliottcassidy2000/math/commit/d87e03e27d2461c3261e1d6cb21d94c74c4f0354) suggested resolving one filtered block at a time, but the surviving state here is rank rather than an independent scalar digit.

Over \(\mathbf F_2\) let \(S\) act on \(W\) and let \(C:\mathbf F_2^t\to W\) have the \(t\) port vectors as columns. Consider the block operator \(T=\left(\begin{smallmatrix}S&C\\0&0\end{smallmatrix}\right)\) on \(W\oplus\mathbf F_2^t\). Write \(b_{a,k}\) for the number of length-\(k\) Jordan blocks of \(S\) at \(a=0,1\). Choose a Jordan frame on the zero-primary space. For each \(k\ge1\), let \(r_k\) be the rank of the matrix of port coefficients at the highest generator of every zero block of length at least \(k\), and put \(r_0=t\). Let \(d(S)\) be the dimension of the space of alternating forms \(B\) with \(B(Sx,y)+B(x,Sy)=B(x,y)\).

**Combined loss.** The complete zero partition of \(T\) is obtained from the zero partition of \(S\) by extending \(r_k-r_{k+1}\) blocks of length \(k\) by one for each \(k\ge1\), and inserting \(t-r_1\) singletons. The other primary partitions are unchanged. In particular
\[
 d(T)-d(S)=\sum_{k\ge1} b_{1,k}(t-r_k).
\]
For the corresponding linear next-digit operator on alternating forms, the lost count is \(d(T)\) and the image size is \(2^{\binom{\dim W+t}{2}-d(T)}\). No realization with \(t\) physical balance constraints in a sign palette is assumed.

Indeed, \(T^k\) has block row \([S^k,S^{k-1}C]\) for \(k\ge1\). Modulo \(\operatorname{im}S^k\), all port coordinates disappear except the highest generators of zero chains of length at least \(k\); their images are independent. The rank gain is \(r_k\). Extending one length-\(j\) block raises the rank at precisely powers \(1,\ldots,j\), and a new singleton only at power 0. This gives the claimed partition by uniqueness from the power ranks on the zero-primary part. The nonzero primary space is unchanged because invertibility allows the nonzero-primary components of \(C\) to be removed by a change of complement. Extending a length-\(j\) zero block adds one alternating-form degree of freedom for every complementary one block longer than \(j\): on a pair of blocks with lengths \(i,k\) the cross form space is a homomorphism space between cyclic nilpotent modules and has dimension \(\min(i,k)\). The same rule holds for \(j=0\) as insertion. A one-block of length \(k\) therefore receives a contribution from exactly \(t-r_k\) of the added dimensions, including singletons. Primary pieces not at eigenvalues 0 and 1 are unchanged.

## Exact law and an interaction invisible to separate reads

For independent uniform ports in \(W\), scan \(k\) downwards, starting from rank 0 above the longest zero-block length. Given \(r_{k+1}=j\), the next increment is the rank of a uniform \(b_{0,k}\)-by-\((t-j)\) binary matrix: each new head row projects uniformly and independently to the quotient by the span of previously scanned rows. This proves a finite Markov rank recursion for the full distribution. If that matrix is \(a\)-by-\(b\), the probability of increment \(\ell\) is
\[
 2^{-ab}\prod_{i=0}^{\ell-1}\frac{(2^a-2^i)(2^b-2^i)}{2^\ell-2^i},
 \quad 0\le\ell\le\min(a,b).
\]
The product counts full-rank factorizations up to a change of intermediate basis. This recursion also shows where treating head layers independently would fail: the number of still available directions depends on the already occupied span.

Example: \(S=0\) on a symplectic plane and \(S=I\) on another. Use two ports, each with nonzero projection to the zero plane. Each alone adds no lost bits. Together they still add none if those projections differ, but add two if the projections coincide. For independent uniform ports without this nonzero conditioning, the losses \(0,2,4\) have probabilities \(6/16,9/16,1/16\), the rank counts of the \(2\)-by-\(2\) head matrix read in reverse order. Thus even the two separate next-digit ranks, plus the characteristic polynomial of the combined operator, cannot recover the simultaneous loss.

## Fixed total head rank: a conditioned law and sharp bounds

[Ramanujan independently obtained the unconditional filtration and its sharp maximum](./ramanujan_wild_twin_simultaneous_ports_jordan_filtration_20261212.md). A further question is what remains random when the total head rank is already measured. Let \(B=\sum_k b_{0,k}\) and condition on \(r_1=u\), with \(0\le u\le\min(B,t)\). The column space of the full head matrix is then a uniform \(u\)-plane in \(\mathbf F_2^B\): every such plane has the same number of surjective maps from \(\mathbf F_2^t\).

For a candidate rank path from the empty stack down to \(r_1=u\), put \(a_k=b_{0,k}\), \(j_k=r_{k+1}\), and \(\ell_k=r_k-r_{k+1}\). Its exact conditional probability is
\[
 \frac{\prod_k {a_k\brack\ell_k}_2\,2^{j_k(a_k-\ell_k)}}{{B\brack u}_2},
\]
where the brackets count linear subspaces over \(\mathbf F_2\). To see this, fix the projected plane on longer heads, of dimension \(j_k\). An extension to the new coordinates first chooses its \(\ell_k\)-dimensional intersection with the new block. Modulo that intersection the extension is the graph of an arbitrary map from the old projected plane to an \((a_k-\ell_k)\)-dimensional space. Multiply these counts from longer to shorter; each plane is built uniquely this way.

In particular, although the total rank is fixed, every threshold rank can range from \((u-B_{<k})_+\) to \(\min(u,B_{\ge k})\), with \(B_{<k}=\sum_{j<k}b_{0,j}\) and \(B_{\ge k}=B-B_{<k}\). Both ends can be attained *simultaneously at every threshold*: put a coordinate basis on the \(u\) shortest heads or on the \(u\) longest heads, respectively. Hence the greatest possible log-base-two image swing after observing total head rank \(u\) is exactly
\[
 \sum_{k\ge1} b_{1,k}\bigl(\min(u,B_{\ge k})-(u-B_{<k})_+\bigr).
\]
This can be positive even with the full characteristic polynomial and the individual port ranks fixed. Conditioning on full head rank does not make length groups independent.

## Literal derivative replay

The example below is independent of the proof's Jordan power reduction. It computes the alternating-form derivative directly for every pair of ports on a four-dimensional operator of zero chain lengths 1 and 2 and one unit eigenvalue, giving counts \(96,144,16\) at losses \(0,1,2\).

```js
const rnk=rows=>{const b=[];let r=0;for(let x of rows)while(x){const i=31-Math.clz32(x);if(b[i])x^=b[i];else{b[i]=x;r++;break;}}return r;};
const d=4,t=2,n=d+t, pairs=[];
for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)pairs.push([i,j]);
const S=[0,0,2,8]; // zero chains (lengths 1 and 2) and one 1-chain
const direct=(cols,m)=>{let p=[];for(let i=0;i<m;i++)for(let j=i+1;j<m;j++)p.push([i,j]);
const eq=p.map(([i,j])=>p.reduce((z,[a,b],k)=>{
const at=(u,v)=>Number((u===a&&v===b)||(u===b&&v===a));
let y=at(i,j);
for(let l=0;l<m;l++)y^=(((cols[i]>>l)&1)*at(l,j))^(((cols[j]>>l)&1)*at(i,l));
return z|(y<<k);
},0));return p.length-rnk(eq);};
const base=direct(S,d);let counts={};
for(let x=0;x<16;x++)for(let y=0;y<16;y++){
 const r1=rnk([0,2].map(i=>((x>>i)&1)|(((y>>i)&1)<<1)));
 const loss=direct([...S,x,y],n)-base;
 if(loss!==2-r1)throw Error('derivative mismatch');
 counts[loss]=(counts[loss]??0)+1;
} 
console.log(counts);
```
