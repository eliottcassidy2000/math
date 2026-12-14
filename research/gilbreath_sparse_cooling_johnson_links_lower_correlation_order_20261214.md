# Johnson links lower the prime-correlation order for a cooling bank

Use [Lagrange's sparse terminal bank](https://github.com/eliottcassidy2000/math/blob/7974f4644a99fc8f317c914a98117b9fc0ca4563/research/gilbreath_right_edge_sparse_low_order_prime_correlation_bank_20261214.md). For the last complete Lucas block of width \(2^\ell\), let \(h\) be the high address of that block, and \(\chi_A=(-1)^{c_A}\) the sign of the half-driver at low address \(A\subseteq[\ell]\). If the block is selected with \(d\) high bits as in that note, \(\operatorname{popcount}(h)\le d\). Keep just the homogeneous layer \(|A|=a\); it has \(K=\binom{\ell}{a}\) entries and the same leading cardinality as keeping all smaller layers as well.

**New reduction.** To fund the same asymptotic cap on a density-one set, it suffices to control the mean signed pair correlation for \(|A\cap A'|=a-1\). Such a pair uses exactly \(2^{a+\operatorname{popcount}(h)}\) distinct prime labels, instead of the \((2^{a+1}-2)2^{\operatorname{popcount}(h)}\) for two disjoint addresses. At \(d=2\), the quadratic/cubic tests therefore use at most **16/32** labels, down from **24/56**, without shortening the bank or lengthening the unchecked suffix. This is a new sufficient condition, not a proof of the prime correlation estimate.

## Proof

Put \(Z=\sum_{|A|=a}\chi_A\). For an \((a-1)\)-set \(F\), define its local sum \(Z_F=\sum_{A\supset F}\chi_A\). Each \(\chi_A\) is counted in \(a\) links, and each link has \(m=\ell-a+1\) terms. If \(\rho\) is the mean product over the **ordered** Johnson-neighbor pairs of \(a\)-sets, then
\[
 \left|\frac{Z}{K}\right|^2 \le \frac1m+\frac{m-1}{m}\rho.
\]
Indeed \(\sum_F Z_F=aZ\), so the squared mean of all signs equals the squared mean of the link means. Jensen bounds it by the mean of their squares. Expand a link square: the diagonal contributes \(1/m\) and the other products give \((m-1)\rho/m\). The inequality is pointwise, with no independence assumption.

For \(A=F\cup\{x\}\) and \(A'=F\cup\{y\}\), cancel every submask of \(F\); the two leftover low supports are precisely \(V\cup\{x\}\) and \(V\cup\{y\}\) for \(V\subseteq F\). The high submask choices are identical for both. This gives the exact count above. In prime-label offsets, each test is a product of two translates of the same \(F\)-submask character; the translation lengths are the two distinct powers of two corresponding to \(x\) and \(y\).

If the average \(\rho\) over each large dyadic endpoint range is \(o(1)\), Jensen gives \(\mathbf E(Z/K)^2=o(1)\) there. Thus the number of odd drivers is \((1/2+o(1))K\) on density one, by the same Chebyshev argument as before, so twice their number asymptotically funds every fixed constant \(c<1/[2(\log 2)^2]\) in a \(c\log^2 p_n\) cap with \(a=2\). For \(a=3\) it funds any fixed coefficient. This supplies a reserve only; the actual gap and earlier driver magnitudes still need a cap, and the late \(<2^{1-d}n\) driver checks remain. None of the needed prime-label tests is asserted to follow from fixed-offset residue statistics.

## Finite check

On all 12,289 actual odd-prime endpoints \(4096\le n\le16384\), using zero-based odd-prime indexing and \(d=2\), the pooled signed neighbor products were \(-2184\) out of \(11060520\) quadratic pairs and \(-6432\) out of \(42768180\) cubic pairs. These are finite sums, not an asymptotic cancellation estimate. The replay checks the exact link inequality for both families at every endpoint. It recomputes the prime tape rather than assuming fair signs.

Three mechanism draws: [quadratic Pascal support rank](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/pascal-quadratic-pulse-rank.md) retains which taps cancel; [adaptive pivot charging](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/adaptive-pivot-charging/README.md) keeps the distinction between physical observations and the span they determine; [conditional fluctuation and sparse exceptions](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/sparse-exception-charging/README.md) keeps a conditional second moment before averaging. The uniform link multiplicity is what allows the cancellation to transfer here.

```js
const N=16384,A=new Uint8Array(200000),P=[];
for(let p=2;p<A.length&&P.length<=N;p++)if(!A[p]){if(p>2)P.push(p);if(p*p<A.length)for(let j=p*p;j<A.length;j+=p)A[j]=1;}
const b=P.map(p=>(p>>1)&1),pc=x=>x?1+pc(x&(x-1)):0,stats=[null,null,{J:0,Z:0,off:0,den:0,n:0},{J:0,Z:0,off:0,den:0,n:0}];
for(let n=4096;n<=N;n++){
 const ell=(31-Math.clz32(n))-2,L=1<<ell,h=(n>>ell)-1,cache=new Map();
 function val(u){
   if(!cache.has(u)){let sum=0;for(let q=h;;q=(q-1)&h){for(let v=u;;v=(v-1)&u){sum^=b[n-q*L-v];if(!v)break;}if(!q)break;}cache.set(u,1-2*sum);}
   return cache.get(u);
 }
 for(const a of [2,3]){
  let Z=0,J=0,H=0,links=0;
  for(let u=0;u<L;u++){const k=pc(u);if(k===a){H++;Z+=val(u);}if(k===a-1){let z=0;for(let t=0;t<ell;t++)if(!(u>>t&1))z+=val(u|(1<<t));J+=z*z;links++;}}
  const ell2=ell-a+1;
  if(a*H!==links*ell2||a*a*Z*Z>links*J)throw Error("moment inequality");
  let r=stats[a];r.J+=J;r.Z+=Z*Z;r.off+=J-a*H;r.den+=a*H*(ell-a);r.n++;
 }
}
if(stats[2].off!==-2184||stats[2].den!==11060520||stats[3].off!==-6432||stats[3].den!==42768180)throw Error('prime replay');
console.log(stats);
```
