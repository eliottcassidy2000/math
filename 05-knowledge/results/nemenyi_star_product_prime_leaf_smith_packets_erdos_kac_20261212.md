# Prime leaf counts give independent Gaussian Smith packet counts

The [global prime-weight nonagon law](https://github.com/eliottcassidy2000/math/commit/b244c3df94fe338a6b2b26c3556a3298065e99bc) suggests tracking large coefficient primes by the algebraic source of their factors. For products of equal stars the sources are primitive linear forms, except at the collision where integral Boolean chains amplify the exponents. Here both the local packets and their joint large-prime distribution are explicit.

Fix \(d\ge2\), take \(t\) to be prime, and put \(a=t+1\). Consider the product \(S_t^{\square d}\) of \(d\) stars with \(t\) leaves each. Only coefficient primes \(p>d^2\) are counted below. Define
\[
\mathcal A_d=\{(u,v)\in\mathbb Z_{>0}^2:\ u+v\le d,\ \gcd(u,v)=1\}.
\]
The labels consist of the collision label \(0\) and one label for each \((u,v)\in\mathcal A_d\). They are mutually exclusive at each such prime \(p\).

## Complete local packets at the large primes

* If \(p\mid a\), the label is **collision**. With \(e=v_p(a)\), the [equal-star Boolean-chain law](https://github.com/eliottcassidy2000/math/commit/257680ae18f90789929eb3ae448d2702018cf56c) gives factors of valuation \((d-2j+1)e\), multiplicity \(\binom dj-\binom d{j-1}\) for \(1\le j\le\lfloor d/2\rfloor\).
* If \(p\mid u+va\) for \((u,v)\in\mathcal A_d\), the entire packet consists of factors of order \(p^{v_p(u+va)}\), with multiplicity
\[
M_{u,v}(t)=\sum_{h=1}^{\lfloor d/(u+v)\rfloor}
          \frac{d!}{(hu)!(hv)!(d-h(u+v))!}\,(t-1)^{hu}.
\]
* If none of those forms vanishes, there is no \(p\)-primary part.

For \(p\nmid a(a-1)\), the star Laplacian splits integrally at \(p\) into scalar modes of eigenvalues \(0,1,a\), of multiplicities \(1,t-1,1\). Indeed the three eigenvalues are pairwise separated by units, so polynomial projectors over \(\mathbb Z_{(p)}\) give the splitting. In the tensor sum, a nonzero scalar is \(r+sa\) with \(r+s\le d\); terms with \(s=0\) are units. Factoring \((r,s)=h(u,v)\) gives the displayed multiplicity and \(h\) is a unit. Distinct primitive ratios cannot vanish at the same \(p>d^2\) since their nonzero determinant \(uv'-u'v\) has magnitude at most \(d^2\). Nor can one vanish with \(a\). When \(p\mid a-1\) the zero star mode still splits from the other modes, whose reduction is a scalar 1 plus a nilpotent. In a product block with \(r>0\) nonzero modes the reduction is \(rI\) plus a nilpotent (commuting nilpotents sum to a nilpotent), so it is invertible because \(r\le d<p\). This branch supplies no \(p\)-torsion. It is consistent with the forms: \(a\equiv1\), so all \(u+v a\equiv u+v\) are units.

For \(d\ge3\), the collision primes are exactly the large primes at which some critical-group factor exceeds the \(p\)-part of the eigenvalue lcm. Each contributes precisely
\[
\kappa_d=\binom d{\lfloor(d-1)/2\rfloor}-1
\]
such elementary divisors, by counting the Boolean chains of length bigger than one. At \(d=4\), that is three; the other two 5-type factors have the ordinary eigenvalue exponent.

## A joint Erdős–Kac law along prime leaf counts

For each label let \(N_i(t)\) count its coefficient primes \(p>d^2\), counted once each regardless of valuation. Choose \(t\) uniformly among primes up to \(X\). Then the entire vector
\[
\left(\frac{N_i(t)-\log\log X}{\sqrt{\log\log X}}\right)_i
\]
converges to **independent standard normals**. This includes the amplified-prime count \(N_0(t)\); the number of its above-spectrum elementary divisors is exactly \(\kappa_d N_0(t)\). For \(d=4\) the six packet sources are \(t+1,t+2,t+3,t+4,2t+3,3t+4\). The law is also unchanged on any fixed reduced congruence class for \(t\). Counting only primes where the associated linear form has valuation exactly one gives the same vector limit.

### Moment comparison

Let \(U=\log\log\log X\) and \(y=X^{1/U}\) for sufficiently large \(X\). The number of prime divisors above \(y\) of any of the fixed linear forms is \(O_d(U)\) deterministically, which is \(o(\sqrt{\log\log X})\). Ignore the fixed finite set of primes dividing the conditioning modulus. For every remaining \(d^2<p\le y\), each label specifies one distinct nonzero residue of \(t\) mod \(p\), so the comparison model is an independent categorical variable at each \(p\), with probability \(1/(p-1)\) per label and the remaining probability for no label. Its means and variances are \(\log\log y+O_d(1)\), and cross-covariances are bounded since \(\sum_p(p-1)^{-2}\) converges. All fixed joint cumulants of order at least three are \(O_d(\log\log y)\) before normalization (sum the bounded-variable cumulants over primes). The normalized moments are therefore the moments of independent standard normals. Replacing \(\log\log y\) by \(\log\log X\) changes the means by \(O(\log U)=o(\sqrt{\log\log X})\).

For the actual primes, expand a fixed mixed raw moment through the cutoff \(y\). Repeated copies of one prime and label are idempotent, while two different labels at one prime give zero. Every remaining term asks for one reduced residue mod the squarefree product of at most as many primes as the moment order. The Chinese remainder theorem also incorporates any fixed reduced congruence condition on \(t\). For a fixed moment order each modulus is used only boundedly many times, since both the number of labels and the number of prime slots are fixed. The [Bombieri–Vinogradov theorem](https://pub.math.leidenuniv.nl/~evertsejh/ANT-Chapter11.pdf) gives a total count discrepancy \(O_{d,A}(X/\log^A X)\) for every fixed \(A\), since all moduli here are at most a fixed multiplier times \(y^{O(1)}=X^{o(1)}\). After dividing by the size of the prime sample and centering the moments, the errors still vanish. The resulting normal moments determine the limit. The same estimates applied to moduli \(p^2\le y^2\) show that the expected number of primes through \(y\) with valuation at least two is bounded: each form gives a single reduced residue mod \(p^2\), and \(\sum_p1/\varphi(p^2)<\infty\). Markov's inequality and the deterministic large-prime tail finish the valuation-one version.

The latter statement filters the valuation of the **linear source**; at a collision prime its actual critical-group factors can still have much higher exponents. These are prime **leaf counts** of the literal star-payment family, not prime gaps or weighted-nonagon switch weights.

## Finite checks

The replay verifies mutual exclusion and scalar summand multiplicities for thousands of large-prime chart instances. It also checks the list of primitive forms in degree four. The collision Smith factors are the separate Boolean-chain theorem cited above.

```js
const gcd=(a,b)=>b?gcd(b,a%b):a, ps=[];
for(let n=2;n<=1900;n++)if(ps.every(p=>n%p))ps.push(n);
function pairs(d){
 const A=[];
 for(let u=1;u<d;u++)for(let v=1;u+v<=d;v++)if(gcd(u,v)===1)A.push([u,v]);
 return A;
}
let checks=0;
for(let d=2;d<=9;d++)for(const k of ps.slice(0,30))for(const p of ps.filter(p=>p>d*d&&p<100)){
 const a=k+1,A=pairs(d),hits=A.filter(([u,v])=>(u+v*a)%p===0);
 if(hits.length+(a%p===0?1:0)>1)throw Error("collision");
 const positive=[];
 for(let r=1;r<d;r++)for(let s=1;r+s<=d;s++)if((r+s*a)%p===0)positive.push([r,s]);
 const pred=hits.flatMap(([u,v])=>Array.from({length:Math.floor(d/(u+v))},(_,h)=>[(h+1)*u,(h+1)*v]));
 if(JSON.stringify(positive)!==JSON.stringify(pred))throw Error("multiple");
 if(p===k&&(hits.length||a%p===0))throw Error("leaf-unit branch");
 checks++;
}
if(JSON.stringify(pairs(4))!=="[[1,1],[1,2],[1,3],[2,1],[3,1]]")throw Error("degree four");
console.log({checks});
```
