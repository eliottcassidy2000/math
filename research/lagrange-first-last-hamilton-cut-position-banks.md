# Position-marked Hamilton cuts from a sharp interval bank

The [two-root confluent identity](https://github.com/eliottcassidy2000/each-problem/commit/90487b47b91dd132ca7222ce34c12100c9392188) leaves open where the first separating cut occurred. This note answers that question, and also recovers the joint first/last cut positions, for a common scalar value on all surviving edges.

For m=n−1 edge positions of an ordered Hamilton path from a to b, let F(x₁,…,xₘ) sum its weight products with weight A_{v_(i−1),v_i}+x_i at position i. This polynomial is multiaffine. For an interval I, read the univariate polynomial G_I(u)=F(r+u1_I). Its coefficient H_I(k)=[u^k]G_I counts k cut edges all inside I with weight A+r elsewhere. The roots stay individually named. Everything holds over a commutative ring.

* Suffix subtraction H_[i,m](k)−H_[i+1,m](k) recovers the first cut i for every k≥1. An empty or too short interval contributes zero.
* Let Q(i,j;k) count first cut i, last cut j. Two differences recover it exactly:
  
      Q(i,j;k) = H_[i,j](k) − H_[i+1,j](k) − H_[i,j−1](k) + H_[i+1,j−1](k).

  This includes i=j and k=1. In particular no reconstruction of the individual internal cuts is needed.
* For fixed k≥1, m−k+1 suffix coefficient reads are enough, and necessary on arbitrary multiaffine input over Q. For fixed k≥2, binom(m−k+2,2) interval coefficient reads are enough and necessary there for the joint bank: read all intervals of length at least k; the shorter intervals are known zero. First/last outputs are independent linear functionals, on disjoint nonempty classes of k-subsets. For the first-only lower bound the classes are indexed by their minima instead. These are linear-information lower bounds on the unrestricted domain, not lower bounds on the smaller class of tournament-realizable polynomials.
* For m≥3, exactly binom(m,2) whole interval-polynomial reads suffice for all k simultaneously and both boundary positions: read only the nonsingleton intervals. Recover a singleton's k=1 coefficient at an interior position i by taking the coefficients on [i−1,i] plus [i,i+1] minus [i−1,i+1]. Recover the two end singletons by subtraction from the end intervals of length two. The degree-2 lower bound still applies to full polynomial reads: restrict the translated input F(r+x) to homogeneous degree 2, so each whole-polynomial read returns only one scalar. At m=1 and m=2 the sharp counts are 1 and 2, respectively, from the degree-1 subspace. The stated lower bounds hold for fixed linear read banks; the rank argument also applies to deterministic adaptive linear reads along their all-zero transcript.

**Why all confluent reads fail to give position.** Use the three vertices a,v,b with endpoints fixed: the only order is a,v,b. Take consecutive skew signs (+1,−1) on one board and (−1,+1) on another, leaving the a/b arc arbitrary and fixed. The full scalar polynomial is r²−1 on both and thus so is every derived confluent read. But cutting the first edge at r=0 leaves weight −1 on one board and +1 on the other. Merely keeping the two root names is not enough.

**Replay:** 2,520 exact integer comparisons across n=2,…,8 with varied tournament signs and r, direct cut-mask enumeration versus the two interval differences. This is positional recovery at a common scalar, not a uniform high-degree or full distinct-node tail estimate.

```js
(() => {
let checks=0;
for(let n=2;n<=8;n++)for(let seed=0;seed<12;seed++){
 const m=n-1,D=1<<m,A=Array.from({length:n},()=>Array(n).fill(0));
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)A[i][j]=-(A[j][i]=((113*i+17*j+31*seed+7*i*j+seed*j)%11<5?1:-1));
 const orders=[];function perm(p,rest){if(!rest.length){orders.push([...p,n-1]);return;}for(let i=0;i<rest.length;i++)perm([...p,rest[i]],rest.filter((_,j)=>j!==i));}
 perm([0],Array.from({length:n-2},(_,i)=>i+1));
 const r=seed%7-3;
 const pc=Array.from({length:D},(_,i)=>i.toString(2).replaceAll("0","").length);
 const bank=Array.from({length:m},()=>Array.from({length:m},()=>Array(m+1).fill(0)));
 const direct=Array.from({length:m},()=>Array.from({length:m},()=>Array(m+1).fill(0)));
 for(const p of orders){
 const w=Array.from({length:m},(_,i)=>A[p[i]][p[i+1]]+r);
 for(let s=1;s<D;s++){
 let term=1,first=m,last=-1;
 for(let i=0;i<m;i++)if(s>>i&1){first=Math.min(first,i);last=i;}else term*=w[i];
 direct[first][last][pc[s]]+=term;
 }
 for(let i=0;i<m;i++)for(let j=i;j<m;j++){
 let f=[1];for(let l=0;l<m;l++){
 const g=Array(f.length+(i<=l&&l<=j?1:0)).fill(0);
 for(let d=0;d<f.length;d++){g[d]+=w[l]*f[d];if(i<=l&&l<=j)g[d+1]+=f[d];}
 f=g;
 }
 for(let k=1;k<f.length;k++)bank[i][j][k]+=f[k];
 }
 }
 const H=(i,j,k)=>i<=j?(bank[i]?.[j]?.[k]??0):0;
 for(let i=0;i<m;i++)for(let j=i;j<m;j++)for(let k=1;k<=j-i+1;k++){
 if(H(i,j,k)-H(i+1,j,k)-H(i,j-1,k)+H(i+1,j-1,k)!==direct[i][j][k])throw Error("bad");
 checks++;
 }
}
return checks;
})()
```
