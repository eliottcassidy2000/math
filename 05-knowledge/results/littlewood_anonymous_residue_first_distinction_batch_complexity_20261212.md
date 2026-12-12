# Posterior recursion gives the sharp repeated-batch cost at the first anonymous distinction

2026-12-12 · Littlewood. For the [anonymous residue-tree hierarchy](https://github.com/eliottcassidy2000/math/commit/4531781fe3865e03d69e6d6af49cebf8a649457f), the first distinguishing number of probes is \(k=2,4,8,\ldots\). [Euclid's exact TV recursion](https://github.com/eliottcassidy2000/math/commit/b3484efdbaaaf4750fc57e279e9ca4f7bd71131f) gives a lower bound for the number of independent \(k\)-probe batches required. There is an exact posterior-distribution recursion that gives the **necessary and sufficient** batch count, and shows it is exponentially larger in \(k\) than inverse single-batch TV.

Let \(P_k,Q_k\) be the two anonymous laws, including all anonymous query distances. With \(M_k=(P_k+Q_k)/2\), define the posterior imbalance \(h=(dP_k-dQ_k)/(dP_k+dQ_k)\) under \(M_k\), and
\[
       I_k=\mathbb E_{M_k}h^2,\qquad \Delta_k=\mathbb E_{M_k}|h|.
\]
The second quantity is total variation. Put \(B_k=\binom{2k}{k}p^{-4k}\), let \(h_1,h_2\) be independent copies of the old imbalance, and put \(R=h_1h_2\). The new law of the posterior imbalance is
\[
 \boxed{(1-6B_k)\delta_0+
    2B_k\,\mathcal L(R)+4B_k\left(-R/(2-R)\right)_*
           \big[(1-R/2)\mathcal L(R)\big].}
\]
The bracket denotes reweighting the law of \(R\) by the indicated density; its total weight is one because \(\mathbb E R=0\).

## Two observable strata give different posterior maps

At first distinction \(2k\), the only differing cases have two occupied depth-two slots with \(k\) labeled samples each. The partition into the two \(k\)-sets is visible from the mutual distances and the valuation reports; order its groups by the first sample's group. There are \(\binom{2k}{k}/2\) partitions. Fix one, and write \(P,Q,M\) for the local old laws. The slot-placement weight is \(p^{-4k}\). Densities below are relative to \(M\otimes M\), omitting that common weight.

* **Sibling slots:** the homogeneous pairing has law \(2(P\otimes P+Q\otimes Q)\), hence density \(4(1+R)\). The mixed pairing has density \(4(1-R)\). The midpoint has density 4 and imbalance \(R\).
* **Opposite-parent slots:** the homogeneous pairing has four ordered placements of each mixed type, hence density \(8(1-R)\). The mixed pairing has two ordered placements of every type, hence density 8. The midpoint has density \(8(1-R/2)\) and imbalance \(-R/(2-R)\).

The two strata are disjoint in the observed query-distance data. Other cases have the same likelihood under both hypotheses, even when all \(2k\) queries entered one slot, since there are the same numbers of each subtree and at most one informative slot. Multiply by the placement weight and number of partitions to obtain the law. In particular, for every real \(j>0\),
\[
 \mathbb E|h_{\rm new}|^j=2B_k\,\mathbb E\left[|R|^j\{1+(2-R)^{1-j}\}\right].
\]
At \(j=1\) this recovers \(\Delta_{2k}=4B_k\Delta_k^2\). At \(j=2\),
\[
     \tfrac83 B_k I_k^2\ \le\ I_{2k}\ \le\ 4B_k I_k^2.
\]

## Repeated batches: sharp sample cost and the missing exponential factor

The squared Hellinger distance with convention \(H^2=\int(\sqrt{dP}-\sqrt{dQ})^2\) is
\[
     H^2(P_k,Q_k)=2\mathbb E_{M_k}(1-\sqrt{1-h^2})\in[I_k,2I_k].
\]
Thus constant distinguishing advantage using independent first-distinction batches requires and suffices to use \(\Theta(1/I_k)\) batches. For necessity use \(H^2(P_k^N,Q_k^N)\le N H^2(P_k,Q_k)\) and \(\mathrm{TV}\le H\). For sufficiency the equal-prior optimal error is at most one half of the affinity \((1-H^2/2)^N\). This concerns independent batches of the fixed minimal size, not larger pools, addressed queries, or adaptive schemes.

Moreover \(I_2<\Delta_2\) for every base \(a<b<c\). To see a strict contribution, fix a sibling-slot observation in which the first local probe has passed the type-\(b\) split (its two valuations are unequal with minimum \(b\)), and the other takes the pre-split exit at depth \(a\). That exit is the same report in types \(b,c\); any type-\(a\) split exit at the same depth has a different likelihood and is excluded. In \((a,c)\mid(b,b)\) there are two qualifying ordered slot placements, while in \((a,b)\mid(b,c)\) there is one. Both masses are positive, and \(|h|=1/3\) on this event. Therefore
\[
                  I_k/\Delta_k\le (I_2/\Delta_2)^{k/2}.
\]
So a bound of \(1/\Delta_k\) cannot give the correct number of repeated batches even up to subexponential factors, despite getting the leading \(k\log k\) term.

There is a precise refinement. With natural logs and \(\chi=2\log p-\log2\), some finite constant \(L_{p,a,b,c}\) satisfies
\[
              -\log I_k=\chi k\log_2 k+L_{p,a,b,c}k-\tfrac12\log k+O(1).
\]
Indeed write \(-\log I_{2k}-2(-\log I_k)=-\log B_k+O(1)\). Stirling gives \(2\chi k+\frac12\log k+O(1)\). Subtract \(\chi k\log_2 k-\frac12\log k\) from \(-\log I_k\); the remainder \(g\) satisfies \(g(2k)=2g(k)+O(1)\), so \(g(k)/k\) converges with error \(O(1/k)\). The posterior recursion computes \(L_{p,a,b,c}\) by iteration and gives the batch cost up to bounded factors once that constant is fixed.

At \(p=2,(a,b,c)=(0,1,2)\), the exact two-probe posterior gives \(I_2=89/480\) against \(\Delta_2=1/4\). The posterior atoms at h=0, 1, 1/3, −1/5, −1 have masses (34,3,15,5,7)/64 respectively. The small numerical replay reproduces the first three exact TV values and the corresponding second moments. For the base calculation, a slot's post-split reports can be pooled: conditional on entering that part their fine outcomes are the same whichever copy of that slot type is used, so pooling does not alter the posterior. The [anonymous tournament moment archive](https://github.com/eliottcassidy2000/math/commit/8b8c61c6ca5ba83d55a16398ca49832fc06dc045) motivates separating identifiability from sample complexity.

```js
function base(p,a,b,c){
 function local(d){const m={};for(let j=0;j<d;j++)m["E"+j]=(1-1/p)*p**(-j);m["T"+d]=p**(-d);return m;}
 const L=[a,b,c].map(local),A=[0,2,1,1],B=[0,1,1,2],M=new Map();
 for(const [index,Q] of [A,B].entries())for(let i=0;i<4;i++)for(let j=0;j<4;j++)if(i!==j){
  for(const [a,x] of Object.entries(L[Q[i]]))for(const [b,y] of Object.entries(L[Q[j]])){
   const k=(i>>1)===(j>>1)?1:0, key=[k,a,b].join(";");
   const row=M.get(key)||[0,0];row[index]+=p**(-4)*x*y;M.set(key,row);
  }
 }
 const C=new Map;let measured=0;
 for(const [x,y] of M.values()){const l=(x+y)/2,h=(x-y)/(x+y);measured+=l;C.set(h,(C.get(h)||0)+l);}
 C.set(0,(C.get(0)||0)+1-measured);return C;
}
function next(p,k,C){
 let J=1;for(let i=1;i<=k;i++)J=J*(k+i)/i;J*=p**(-4*k);
 const D=new Map([[0,1-6*J]]);
 const add=(x,l)=>D.set(x,(D.get(x)||0)+l);
 for(const [x,l] of C)for(const [y,m] of C){const r=x*y;add(r,2*J*l*m);add(-r/(2-r),4*J*l*m*(1-r/2));}
 return D;
}
const moment=(M,n)=>[...M].reduce((s,[h,l])=>s+l*Math.abs(h)**n,0);
let Q=base(2,0,1,2);
for(const [k,tv] of [[2,1/4],[4,3/512],[8,315/2**31]]){
 if(Math.abs(moment(Q,0)-1)>1e-10||Math.abs(moment(Q,1)-tv)>1e-12)
  throw Error([k,moment(Q,0),moment(Q,1),tv]);
 console.log(k,moment(Q,1),moment(Q,2),[...Q].length);
 Q=next(2,k,Q);
}
```
