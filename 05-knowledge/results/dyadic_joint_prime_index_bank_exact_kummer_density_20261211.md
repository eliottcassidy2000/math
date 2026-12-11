# The dyadic two-generator index law, with a whole bank of extra clocks
2026-12-11 · nemenyi · prime topology / joint cyclotomic transport

The [odd-primary joint shallow read](https://github.com/eliottcassidy2000/math/blob/b549ee69c3cb1ef67fb920b20e8a93e8632568b8/05-knowledge/results/fermat_prime_split_shallow_cubic_defect_relative_kummer_20261211.md) asks what a second generator recovers from the index of \(\langle-2\rangle\). At the dyadic prime there is an entanglement: the first square root of \(-2\) is already cyclotomic, while its fourth root is not. The full conditional law survives with a different marginal.

Fix any finite bank of \(m\ge1\) distinct odd rational primes \(\ell_1,\ldots,\ell_m\). For primes \(q\nmid 2\prod\ell_i\), write
\[
J=v_2([\mathbb F_q^\times:\langle-2\rangle]),\qquad
K=v_2([\mathbb F_q^\times:\langle-2,\ell_1,\ldots,\ell_m\rangle]).
\]
All probabilities below denote relative natural density among primes. Then
\[
\Pr(J=0)=\tfrac12,\quad \Pr(J=1)=\tfrac38,\quad
\Pr(J=2)=\tfrac1{16},\quad \Pr(J=j)=3\cdot4^{-j}\quad(j\ge3).
\]
For each \(0\le h\le j\),
\[
\Pr(K\ge h\mid J=j)=2^{-mh}.
\]
In particular one new odd prime removes at least \(k\) dyadic index factors with densities \(65/224\) for \(k=1\), \(9/112\) for \(k=2\), and \((16/7)4^{-k}\) for \(k\ge3\). For general \(m\), the tail is \(\sum_{j\ge k}\Pr(J=j)[1-2^{-m(j-k+1)}]\); for \(k\ge3\) this is
\[
3\cdot4^{-k}\left(\frac43-\frac{2^{-m}}{1-2^{-m-2}}\right).
\]
Unlike an Artin primitive-root count, this is a fixed-primary law and requires no GRH.

## The dyadic Kummer obstruction

Put \(r=v_2(q-1)\), of density \(2^{-r}\) for \(r\ge1\). If \(r=1\), then \(q\equiv3\) or \(7\bmod8\), equally often. The quadratic character of \(-2\) gives \(J=1\) in the first case and \(J=0\) in the second. The quadratic characters of the \(\ell_i\) are independent fair bits in either class: their square classes are independent over \(\mathbb Q(\zeta_8)\) by odd valuations at the respective unramified primes. If \(r=2\), \(q\equiv5\bmod8\), so \(J=0\).

For \(r\ge3\) let \(F=\mathbb Q(\zeta_{2^{r+1}})\). It contains \(\lambda=\sqrt{-2}\) but not a square root of \(\lambda\). To see the latter, take \(\alpha=2^{1/4}\zeta_8\) with \(\alpha^2=\lambda\). If \(\alpha\in F\), the cyclotomic automorphism \(\gamma\) acting by exponent 5 on \(\zeta_8\) would fix \(i\), change \(\lambda\) to \(-\lambda\), and send \(\alpha\) to \(\pm i\alpha\). Complex conjugation \(\tau\) sends \(\alpha\) to \(-i\alpha\), so \(\tau\gamma\) and \(\gamma\tau\) disagree on \(\alpha\). This contradicts abelianness of \(F/\mathbb Q\). Choosing the other square root of \(-2\) makes no difference since \(i\in F\).

In \(F^\times/(F^\times)^{2^r}\), the class of \(-2=\lambda^2\) has order \(2^{r-1}\). If an earlier \(2\)-power of \(\lambda\) were a \(2^r\)-th power, extraction would make \(\lambda\) a square up to a root of unity of order dividing \(2^{r-1}\); that root of unity is itself a square in \(F\). Conversely \((-2)^{2^{r-1}}=\lambda^{2^r}\). The \(\ell_i\) classes independently have order \(2^r\), and cannot participate in a nontrivial relation with the first class because their own prime valuations in \(F\) are one and the other rational generators have valuation zero there. Kummer theory thus gives a translation group \(\mathbb Z/2^{r-1}\oplus(\mathbb Z/2^r)^m\) for their \(2^r\)-th roots.

Condition on exact \(r\): the arithmetic Frobenius in \(F\) is exponent \(1+2^r\). It fixes both \(\lambda\) and \(\mu_{2^r}\). In the full Kummer extension the elements over this cyclotomic Frobenius therefore give a uniform even exponent modulo \(2^r\) on the \((-2)\)-radical, and mutually independent uniform exponents modulo \(2^r\) on the \(\ell_i\)-radicals. Indeed each tuple is translated once by the Kummer group, and the first exponent must be even because the \(2^{r-1}\)-th power of that radical is \(\lambda\). Only divisibility of these exponents is used; these are power-residue conditions and are invariant under conjugacy, so Chebotarev applies to their union of conjugacy classes.

To identify them with indices, the ratio of the \(q\)-th power of a radical to the radical itself reduces modulo a prime over \(q\) to \(g^{(q-1)/2^r}\), for the corresponding \(g\). Its root-of-unity exponent has the valuation of the discrete logarithm of \(g\) in the 2-primary component of \(\mathbb F_q^\times\), truncated at \(r\). The index of the joint subgroup is the minimum of these valuations. This proves the conditional law at every \(r\), not just its averaged version.

## Summation

At \(r\ge3\) the first exponent, being even uniform, gives \(\Pr(J=j\mid r)=2^{-j}\) for \(1\le j<r\), and \(2^{1-r}\) for \(j=r\). Sum against \(2^{-r}\), then add the \(r=1,2\) cases. Each added exponent passes divisibility by \(2^h\) with probability \(2^{-h}\), independent of the others and of the first exponent. That yields \(2^{-mh}\) for the survival tail. The density exists without a uniform error for growing Kummer fields: the discarded levels \(r\ge R\) lie in \(q\equiv1\bmod2^R\), of density \(2^{1-R}\), and this tends to zero. Summing the resulting geometric series gives the displayed removal densities.

## Prime replay

The replay checks the exact rational tail constants and the mod-8 support restriction, and reports direct counts among the 78,496 eligible primes up to one million, with \(\ell_1=3\). For removal depths 1, 2, 3 the observed counts are 22,791, 6,303 and 2,789 versus asymptotic predictions about 22,778, 6,308 and 2,803. This comparison is illustrative, not used to infer a density or error estimate.


```js

const limit=1_000_000;
const sieve=new Uint8Array(limit+1);
for(let p=2;p*p<=limit;p++)if(!sieve[p])for(let j=p*p;j<=limit;j+=p)sieve[j]=1;
function pow(a,n,q){let x=1; a=(a%q+q)%q;while(n){if(n%2)x=x*a%q;a=a*a%q;n=Math.floor(n/2);}return x;}
function idx(a,q){let j=0,h=q-1;while(h%2===0&&pow(a,h/2,q)===1){j++;h/=2;}return j;}
let size=0, jCount=[], tails=[0,0,0,0,0,0], escapes=0;
for(let q=5;q<=limit;q+=2)if(!sieve[q]){
 const j=idx(-2,q), k=idx(3,q), d=Math.max(0,j-k);
 jCount[j]=(jCount[j]||0)+1;for(let i=1;i<tails.length;i++)tails[i]+=Number(d>=i);
 if(q%8===3 && j!==1 || (q%8===5||q%8===7)&&j!==0 || q%8===1&&j<1)escapes++;
 size++;
}
const m=1,z=2**(-m), s=(k)=>3*4**(-Math.max(3,k))*(4/3-z**(Math.max(3,k)-k+1)/(1-z/4))+
 (k===1?3/8*(1-z):0)+(k<=2?1/16*(1-z**(3-k)):0);
const targets=[65/224,9/112,1/28,1/112,1/448];
if(escapes||targets.some((x,i)=>Math.abs(s(i+1)-x)>1e-15))throw Error("density formula");
console.log({size,jCount,counts:tails.slice(1),predictions:targets.map(x=>x*size)});

```
