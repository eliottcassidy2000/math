# Erdős #25: a divisor-cover saturation test with bounded GCD branching

December 11, 2026. This extends the [semiprime graph theorem](erdos25_semiprime_graph_saturation_and_relative_compression_erdos_20261211.md) and Euclid's concurrent fixed-rank square-free lift (seminar message 1796961513.417389) to prime powers and also to certain families with unbounded prime rank. The bounded quantity is the number of different actual GCD overlaps viewed by one modulus, not its number of prime factors.

Let \(\mathcal M\subseteq\{2,3,\ldots\}\) be the moduli. Suppose
\[
 B=\sup_{m\in\mathcal M}\#\{\gcd(m,n)>1:n\in\mathcal M\}<\infty ,
\]
where the set counts distinct GCD *values* and includes \(\gcd(m,m)=m\). Then the activated union has natural density one for **every** choice of one residue per modulus if and only if there is **no** set \(D\) of integers \(d>1\) with \(\sum_{d\in D} 1/d<\infty\) such that every \(m\in\mathcal M\) has a divisor in \(D\). The criterion holds in particular when \(\sup_m\tau(m)<\infty\), allowing nonsquare-free moduli. It also applies to arbitrarily complicated pairwise relatively prime moduli (\(B=1\)), and to unbounded-prime-rank families with actual overlaps, for instance disjoint prime pools each supporting a pair of moduli with nontrivial common factor (\(B\le2\)).

## A finite packing estimate

For a finite nonempty family let \(\mathcal G=\{\gcd(f,h)>1:f,h\in\mathcal M\}\). Cost \(d\) by \(1/d\); it covers every \(m\) divisible by \(d\). Let \(C\) be the minimum cost among covers using \(\mathcal G\), and \(H\) the Haar measure of the zero-residue union. Put \(L=B(B+1)/2\). Then
\[
 \frac C{C+BL}\le H\le \min(1,C).
\]
Indeed each \(m\) is covered by at most \(L\) members of \(\mathcal G\). If \(d=\gcd(f,h)\) divides \(m\), then \(d=\gcd(\gcd(m,f),\gcd(m,h))\) with both inner values \(>1\) among that modulus's \(B\) overlaps. The two values are unordered and may be equal.

For the fractional cover linear program let \(P\) be the dual optimum, maximizing \(\sum_m z_m\) subject to \(z_m\ge0\) and \(\sum_{m:\,d\mid m}z_m\le1/d\) for \(d\in\mathcal G\). Rounding all primal weights at least \(1/L\) up to one covers every modulus, so \(C\le LP\). On Haar space let \(X=\sum_m m z_m\,\mathbf1_{m\mid x}\). Its expectation is \(P\), and
\[
 \operatorname{Var}X=\sum_{m,n}z_mz_n(\gcd(m,n)-1)\le BP.
\]
For each fixed \(m\), group the inner sum by \(d=\gcd(m,n)>1\). Each group contributes at most \(d\sum_{n:d\mid n}z_n\le1\); there are at most \(B\) groups. Cauchy–Schwarz gives \(H\ge\Pr(X>0)\ge P/(P+B)\), proving the lower bound. The upper bound is the cover union bound. Unlike a primewise overlap bound, the variance identity keeps the actual depths of multiple occurrences of a prime.

## Countable family and activation

A global Haar hit probability \(H_\infty<1\) bounds the minima for all finite prefixes by \(BLH_\infty/(1-H_\infty)\). Pass to a coordinatewise subsequence of the cover indicators on the countable divisor set. Each \(m\) has finitely many divisors and so remains covered, and Fatou's lemma preserves the cost bound. The cover can even be taken from the global pairwise GCD set. No tail or zero-one reduction is needed.

Conversely suppose a summable divisor cover exists. On the product of prime valuation coordinates, events \(d\nmid x\) are decreasing. They are positively associated, by iterating the elementary one-coordinate inequality for co-monotone functions (or the product correlation inequality). Hence the probability of avoiding all cover divisors is at least \(\prod_{d\in D}(1-1/d)>0\). Thus the centered union fails full Haar coverage. Finite-primewise compression minimizes the union at zero residues for any fixed moduli, including powers, since at each prime the shifted balls have union measure at least their largest member and centering nests them. If the centered Haar union is full, periodic finite prefixes with measures tending to one certify natural density one after any activation that eventually turns each fixed class on. In the reverse direction, [Davenport–Erdős](https://www.renyi.hu/~p_erdos/1936-04.pdf) gives the logarithmic density of the centered integer union as its Haar measure. An activated subset of it cannot have natural density one, since natural density one implies logarithmic density one.

The criterion does not resolve intermediate arbitrary-residue densities. Nor does it claim to work without any boundedness assumption: [the earlier unbounded prime-bank example](https://github.com/eliottcassidy2000/math/commit/a461b2c8f779e0c9f50940ebe71de3e5ae45c4c9) has summably small hit probabilities but forces cost at least one in each of its disjoint large-rank blocks.

## Why composite cover pieces are necessary already at prime rank three

Use disjoint pairs \(\{p_i,q_i\}\) with \(\sum_i 1/\max(p_i,q_i)=\infty\), \(\sum_i1/(p_iq_i)<\infty\), and a disjoint bank of spare primes of divergent reciprocal mass. Take each pair from the first two indices in a consecutive block of four, leaving the third index in a spare class (all four classes diverge by monotonicity and divergence of the whole sequence). Allocate disjoint finite leaf banks \(S_i\) of reciprocal mass at least \(p_iq_i\), and take every modulus \(p_iq_i r\), \(r\in S_i\). The pair divisors \(p_iq_i\) give a finite-cost cover. But a finite-cost set of singleton primes cannot meet all but finitely many center pairs, since hitting a pair costs at least \(1/\max(p_i,q_i)\). For each unhit pair the residual full-modulus mass is at least \(1-\sum_{r\in S_i\ \mathrm{selected}}1/r\). Over the infinitely many remaining pairs this diverges. Singleton vertices plus leftover full moduli are therefore insufficient; the intermediate faces are real information.

## Exact finite replay

The dynamic program prices the actual pairwise GCD cover in integral units of \(1/L_0\) on a finite residue ring of period \(L_0\). It checks both probability bounds by counting residues directly for 786 families, 732 involving a nontrivial prime power.

```js
let seed=321,cases=0,powers=0;
const gcd=(a,b)=>b?gcd(b,a%b):a;
function rand(){seed=(1664525*seed+1013904223)>>>0;return seed/2**32;}
for(const L of [72,180,360,420,900]){
  const ds=Array.from({length:L-1},(_,i)=>i+2).filter(d=>L%d===0);
  for(let t=0;t<160;t++){
    const a=ds.filter(()=>rand()<0.22).slice(0,12); if(!a.length)continue;
    const memo=new Map([[0,0]]);
    const G=[...new Set(a.flatMap(m=>a.map(n=>gcd(m,n))).filter(d=>d>1))];
    const masks=G.map(d=>a.reduce((mask,m,j)=>mask|((m%d===0?1:0)<<j),0));
    function best(mask){
      if(memo.has(mask))return memo.get(mask);
      let first=mask&-mask,v=Infinity;
      for(let j=0;j<G.length;j++)if(masks[j]&first)
        v=Math.min(v,L/G[j]+best(mask&~masks[j]));
      memo.set(mask,v);return v;
    }
    const C=best((1<<a.length)-1), B=Math.max(...a.map(m=>new Set(a.map(n=>gcd(m,n)).filter(d=>d>1)).size));
    const H=Array.from({length:L},(_,x)=>Number(a.some(m=>x%m===0))).reduce((x,y)=>x+y);
    if(!(H<=C&&H*(C+B*B*(B+1)*L/2)>=C*L))throw [L,a,C,B,H];
    cases++; if(a.some(m=>[4,9,25,49].some(p=>m%p===0)))powers++;
  }
}
console.log({cases,powers});
```
