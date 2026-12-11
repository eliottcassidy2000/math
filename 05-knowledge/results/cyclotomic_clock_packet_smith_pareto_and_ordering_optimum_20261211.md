# Optimal cyclotomic packet cuts: a sharp depth–size staircase

**PROVED.** Fix one local cyclotomic chain \(bp^{a_1},\ldots,bp^{a_k}\) with \(p\nmid b,\ a_1<\cdots<a_k\), and let \(d_i=\varphi(bp^{a_i})\) and \(S_j=\sum_{i\le j}d_i\). Consider partitioning the layers into packets and comparing the one common integral clock with the product of the separate packet clocks. Use the \(p\)-primary defect of the [integral restriction map](cyclotomic_clock_packet_separation_exact_smith_defect_20261211.md), not a cubic comparison operator.

For two nonempty packets, the smallest possible number of positive \(p\)-primary Smith factors with largest exponent at most \(h\) is \(S_{k-h}\), and the smallest possible valuation of the defect order is \(h S_{k-h}\), for \(1\le h\le k-1\). Both are attained simultaneously by putting the bottom \(k-h\) layers in one packet and the top \(h\) in the other. In that cut the entire primary defect is
\[
                        (\mathbb Z/p^h)^{S_{k-h}} .
\]
If one demands largest exponent **exactly** \(h\), all other cuts have at least \(S_{k-h}\) factors of that largest order; the displayed cut needs no additional factors. This is a sharp choice between a few long defects and many shallow defects.

There is also a separate order optimum for **any** fixed number of packets, even when only the packet layer counts are fixed: assign consecutive blocks in increasing order of their sizes, with the largest packet on the highest layers. This minimizes the valuation of the defect order. If the number of nonempty packets is \(r\) and their layer counts are free, an optimum is to place the first \(r-1\) layers in separate one-layer packets and the rest together, of valuation \(\sum_{i=1}^{r-1}(k-i)d_i\). These are local statements for one chain; one global partition with additional constraints across several primes need not optimize them simultaneously.

## A two-packet Smith diagram

For each layer \(j\), let \(w_j\) be the sum of degrees of the earlier layers assigned to the opposite packet. These are the widths in the inherited add-one Smith recursion. They are nondecreasing: if consecutive layer colors coincide the widths are equal; if they change, the new width includes \(d_j\) of the previous layer, whereas its predecessor was at most \(S_{j-1}\le d_j\). The degree inequality follows from \(\sum_{a<A}\varphi(p^a)=p^{A-1}\le\varphi(p^A)\), including when some layers are missing. Thus in the bottom-up recursion one can track coordinates persistently: at layer \(j\) add one to the first \(w_j\) columns, extending the old list by zero columns as needed. The complete diagram is the conjugate of the width history,
\[
                 e_i=\#\{j:w_j\ge i\},\qquad 1\le i\le w_k .
\]
It contains the entire Smith list, not just its total size.

If the first color change is at layer \(j_0\), the first positive width is \(S_{j_0-1}\). It follows that \(h'=k-j_0+1\) is the largest exponent and that at least \(S_{k-h'}\) columns have that height. This implies rank at least \(S_{k-h'}\) and total valuation at least \(h'S_{k-h'}\), with equality by keeping the new color on all remaining layers. As \(h'\) increases, \(S_{k-h'}\) decreases and \(h'S_{k-h'}\) is nonincreasing since \(S_{k-h'-1}\le d_{k-h'}\). Thus a cap \(h\) has the optimum stated above. At two layers the formula reduces to a single prime factor for each dimension of the smaller layer.

## More than two packets: the determinant sort

For any partition, the determinant of the local map is, up to a unit, the product of resultants over pairs of distinct packets. This follows by adjoining packets one at a time and dividing by the previous product: the new nonidentity diagonal block is multiplication by that product modulo the incoming packet polynomial. Within the chain the valuation of the resultant between layers \(i<j\) is \(d_i\), since the higher factor is \(p\) times a unit modulo the lower. Write \(c_i\) for the packet color of layer \(i\). Hence the determinant valuation is
\[
 \sum_{i<j,\ c_i\ne c_j}d_i
 =\sum_{t=1}^k(d_t-d_{t-1})\,E_t,\qquad d_0=0,
\]
where \(E_t\) counts the differently colored pairs in the suffix \(t,\ldots,k\).

For a suffix of length \(m\), \(E_t=\binom m2-\sum_a\binom{m_a}2\), with \(m_a\) bounded by the prescribed size of its packet. The vector formed by filling the largest packet capacity first, then the next, majorizes every feasible vector of suffix sizes: the sum of its \(j\) largest coordinates is the minimum of \(m\) and the sum of the \(j\) largest capacities. It therefore maximizes the sum of \(\binom{m_a}2\). A single ordering achieves this greedy suffix simultaneously for every \(m\): arrange packets in consecutive blocks with the largest last. Since all \(d_t-d_{t-1}\ge0\), it minimizes the whole weighted sum. If sizes are not prescribed, capacities \((k-r+1,1,\ldots,1)\) majorize every possible nonempty packet-size vector and realize the same suffix optimum simultaneously. This proves the final claim. The argument minimizes determinant valuation for many packets, not their full many-packet Smith diagram.

## Replay

Node: 6,078 two-packet splits check the diagram widths and sharp depth cap; 179,628 assignments into two to four packets check the determinant optimum.

```js
const sum=x=>x.reduce((a,b)=>a+b,0);
let pairs=0,multipackets=0;
for(const p of [2,3,5])for(let k=2;k<=10;k++){
 const d=Array.from({length:k},(_,j)=>j===0?1:(p-1)*p**(j-1)), hist=Array(k).fill(Infinity), ranks=Array(k).fill(Infinity);
 for(let mask=1;mask<(1<<k)-1;mask++){
  let W=[],c=[0,0];
  for(let j=0;j<k;j++){
   const t=(mask>>j)&1;W.push(c[t^1]);c[t]+=d[j];
  }
  if(W.some((u,j)=>j&&u<W[j-1]))throw Error("monotonic widths");
  const h=W.filter(Boolean).length, v=sum(W), r=W.at(-1);
  if(v<h*sum(d.slice(0,k-h))||r<sum(d.slice(0,k-h)))throw Error("pair bound");
  hist[h]=Math.min(hist[h],v);ranks[h]=Math.min(ranks[h],r);pairs++;
 }
 for(let h=1;h<k;h++)if(hist[h]!==h*sum(d.slice(0,k-h))||ranks[h]!==sum(d.slice(0,k-h)))throw Error("not sharp");
 if(k>8)continue;
 for(let c=2;c<=4;c++){
  function go(w){
   if(w.length<k){for(let j=0;j<c;j++)go([...w,j]);return;}
   const sizes=Array.from({length:c},(_,j)=>w.filter(x=>x===j).length).sort((a,b)=>a-b);
   if(!sizes[0])return;
   const opt=sizes.flatMap((m,j)=>Array(m).fill(j));
   function cost(a){let z=0;for(let i=0;i<k;i++)for(let j=i+1;j<k;j++)if(a[i]!==a[j])z+=d[i];return z;}
   if(cost(opt)>cost(w))throw Error("packet order");multipackets++;
  }
  go([]);
 }
}
console.log({pairs,multipackets});
```
