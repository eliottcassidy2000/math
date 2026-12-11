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

## A depth cap for any number of packets

Let \(r\ge2\) be the number of nonempty packets and let \(h\) cap the largest positive exponent. This is possible iff \(h\ge r-1\). Write \(L=k-h\) for \(1\le h\le k-1\). An optimal partition for both the number of positive factors and their total valuation is:
* one packet of the lowest \(L\) layers;
* \(r-2\) singleton packets, at layers \(L+1,\ldots,L+r-2\);
* one packet of all remaining (highest) layers.

Its positive factors are \(p^h\) repeated \(S_L\) times and, for each of the singleton layers \(i\), \(p^{k-i}\) repeated \(d_i\) times.

First, the exponent of the multipacket defect is the maximum of the exponents of the two-packet cuts separating a single packet from all the rest. Indeed an arbitrary target is a sum of targets supported on one packet. A target supported on packet \(C\) is in the restriction image exactly if its coordinate belongs to \(F_{C^c}R_C\), where \(R_C=\mathbb Z_p[x]/F_C\). Divisibility by each monic polynomial of the other packets is equivalent to divisibility by their product since they are pairwise coprime over the fraction field. Thus each required exponent is tested on a single supported coordinate, and the two-packet cuts give exactly the same supported-coordinate tests. The largest exponent therefore remains \(k-j_0+1\), where \(j_0\) is the first layer whose packet differs from that of layer 1. In particular the first \(L\) layers must share a packet \(A\); to fill the other packets takes \(h\ge r-1\) remaining layers.

For the determinant optimum, move every layer of packet \(A\) above \(L\) into one other nonempty packet \(B\). Each such move incurs \(S_L\) in new cost against the bottom layers but removes pair cost of at least \(d_{L+1}\ge S_L\) against a layer already in \(B\); all other changes are zero or save additional cost. This leaves \(A\) exactly the initial block. The crossing cost to that block is now \(hS_L\); within the top \(h\) layers use the preceding unrestricted determinant optimum for \(r-1\) packets. This proves the displayed partition minimizes order.

For the number of positive Smith factors, reduce modulo \(p\). All packet polynomials reduce to powers of the same squarefree polynomial \(\overline{\Phi_b}\). The image dimension over \(\mathbb F_p\) is just the largest packet degree, since every shorter reduction is determined by the largest. The number of positive exponents is therefore total degree minus largest packet degree. If a largest packet contains the bottom block \(A\), its complement includes at least \(r-1\) top layers; if it omits \(A\), its complement includes \(S_L\) plus at least \(r-2\) top layers. The latter minimal cost is no greater because \(d_{L+r-1}\ge S_L\), and is attained by the displayed choice.

To obtain the full list for this optimum, use that the packets are consecutive in layer order. Divide the source by the entire highest packet polynomial and subtract its residue from the lower packets. Each highest factor is \(p\) times a unit modulo each lower packet, so all lower rows acquire the same multiplier \(p^{\#\text{layers in highest packet}}\). Repeat. A packet of degree \(D_i\) contributes that many identical factors whose exponent is the number of layers in all higher packets. This also gives the exact factors for the unrestricted determinant-minimizing packet order above.

Additional finite check: 59,382 packet assignments under the exponent cap, comparing both optima.

```js
let checked=0;
for(const p of [2,3,5])for(let k=3;k<=8;k++)for(let r=3;r<=Math.min(4,k);r++)for(let h=r-1;h<k;h++){
 const L=k-h,d=Array.from({length:k},(_,j)=>j===0?1:(p-1)*p**(j-1));
 const S=d.slice(0,L).reduce((a,b)=>a+b,0), wantR=S+d.slice(L,L+r-2).reduce((a,b)=>a+b,0);
 const wantV=h*S+d.slice(L,L+r-2).reduce((a,b,j)=>a+b*(k-1-L-j),0);
 let br=Infinity,bv=Infinity;
 function go(c){
  if(c.length<k){for(let j=0;j<r;j++)go([...c,j]);return;}
  if(new Set(c).size!==r)return;
  let w=Array(r).fill(0),v=0,s=d.reduce((a,b)=>a+b,0);
  c.forEach((t,j)=>{v+=w.reduce((a,b)=>a+b,0)-w[t];w[t]+=d[j];});
  br=Math.min(br,s-Math.max(...w));bv=Math.min(bv,v);
  checked++;
 }
 go(Array(L).fill(0));if(br!==wantR||bv!==wantV)throw Error([p,k,r,h,br,bv,wantR,wantV]);
}
console.log({checked});
```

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
