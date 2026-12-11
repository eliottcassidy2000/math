# Fat and null Cantor sets of attainable Erdős #25 densities at the same critical ratio

December 11, 2026. In [Euler's two-modulus construction](https://app.slack.com/archives/C0CR5PHT4LR/p1796961616410149), branching two already yields intervals and attainable-density Cantor sets of dimension between zero and one. At the critical limiting ratio \(1/2\), the same construction gives **both** a positive-Lebesgue-measure Cantor set and a zero-Lebesgue-measure Cantor set of Hausdorff dimension one. For the fat example its measure in the original density coordinate is an exact product, not just positive.

## Put the relative error below the separation scale

Use disjoint triples \(p_i,q_i,r_i\) and moduli \(p_iq_i,p_ir_i\) for \(i\ge J\). In one block, mark the two residues equal or unequal modulo \(p_i\); the two possible survival fractions are
\[
 s_i^+=1-\tfrac1{p_iq_i}-\tfrac1{p_ir_i},\qquad
 s_i^-=s_i^++\tfrac1{p_iq_ir_i}.
\]
(The superscripts refer to the larger or smaller hit fraction.) Put \(a=-\sum_i\log s_i^-\) and \(b_i=\log(s_i^-/s_i^+)>0\). The set of possible natural densities of the activated union is \(f(K)=\{1-e^{-a-y}:y\in K\}\), where \(K\) is the achievement set of the \(b_i\). Indeed, CRT multiplies finite survival fractions, and the convergent reciprocal-modulus sum allows a uniform activated tail bound: on \([1,X]\), a class with \(m\le X\) contributes at most \(2X/m\) and a not-yet-active class contributes zero.

For each positive target \(t_i=C2^{-i}u(i)\) below, let \(x_i=t_i^{-1/3}\). Choose the first three primes strictly above \(x_i\). Applying [Dusart's Proposition 6.8](https://arxiv.org/pdf/1002.0442#page=8) three times puts all three at \(x_i(1+O(1/\log^2 x_i))=x_i(1+O(i^{-2}))\). Since \(x_{i+1}/x_i\to 2^{1/3}>1\), increasing \(J\) makes the triples disjoint. The moduli have summable reciprocals, the number of distinct nontrivial overlaps per modulus is two, and
\[
 b_i=\log(1+(p_iq_ir_i s_i^+)^{-1})=C2^{-i}u(i)(1+O(i^{-2})).
\]
In particular each example has \(b_{i+1}/b_i\to1/2\). The prime approximation is strong enough to detect the gaps, rather than merely determine the limiting ratio.

## Two different outcomes

Write \(R_n=\sum_{i>n}b_i\). Choose \(u(i)=1+i^{-1/2}\) in the fat case and \(u(i)=i^{-1}\) in the null case. Using \(\sum_{k\ge1}2^{-k}=1,\ \sum_{k\ge1}k2^{-k}=2\), Taylor's formula with its summable quadratic remainder gives
\[
\begin{array}{ll}
 \text{fat:}& b_n-R_n=C2^{-n}(n^{-3/2}+O(n^{-2})),\\
 \text{null:}& b_n-R_n=C2^{-n}(2n^{-2}+O(n^{-3})).
\end{array}
\]
Thus in both cases all gaps are strictly open starting at a sufficiently large \(J\). After choosing the digits \(J,\ldots,n\), the remaining closed intervals have common length \(R_n\) and are pairwise disjoint. They shrink to a compact, perfect, nowhere-dense set. Continuity of measure from above gives
\[
 |K|=\lim_{n\to\infty}2^{n-J+1}R_n=
 \begin{cases} C2^{1-J},&\text{fat},\\0,&\text{null}.\end{cases}
\]
The null set still has dimension one. In its \(n\)-th level the smallest separation is bounded below by a constant times \(2^{-n}/n^2\), using the gap estimate for all splitting levels. Give the digits independent fair Bernoulli laws. Each level-\(n\) interval has mass \(2^{-(n-J+1)}\), so at intervals of length \(\asymp2^{-n}/n^2\) the mass is \(O(2^{-n})\). Bracketing any smaller scale between consecutive such lengths proves the mass bound \(O(\ell^\alpha)\) for every \(\alpha<1\). This gives Hausdorff dimension one by the mass distribution principle. The smooth bijection \(f\) is bi-Lipschitz on the compact range, preserving dimension and positive or zero measure.

## Exact fat measure in the density coordinate

Every level cylinder contains the same Lebesgue measure of the fat set: it is a translate of a common tail. Consequently normalized Lebesgue measure on \(K\) is exactly the pushforward of independent fair digits. Integrate \(f'(y)=e^{-a-y}\) with respect to it:
\[
 |f(K)|=
 C2^{1-J}e^{-a}\prod_{i\ge J}\frac{1+e^{-b_i}}2
 =C2^{1-J}\prod_{i\ge J}\frac{s_i^-+s_i^+}{2}.
\]
For these moduli the attainable density set is therefore a Cantor set of positive measure whose normalized Lebesgue law is proportional to \(e^{-a-y}\) times the fair-digit law in the logarithmic coordinate; equivalently its original-coordinate density is uniform on the attainable set. None of this addresses general density existence for Erdős #25.

### Finite numerical replay

This diagnostic checks the first 31 gaps in concrete prime sequences with \(C=1\), using an upper bound on the entire infinite tail beyond the last computed index. The proof of eventual separation is the error estimate above, not a floating-point sign test.

```js
function prime(p) {
  if (p%2===0) return p===2;
  for(let d=3;d*d<=p;d+=2)if(p%d===0)return false;
  return p>1;
}
for (const [name,u] of [
  ["fat",n=>1+1/Math.sqrt(n)],
  ["thin",n=>1/n],
]) {
  const start=60,end=105,B=new Map();
  for(let n=start;n<=end;n++) {
    const x=(2**n/u(n))**(1/3);
    let p=Math.floor(x)+1,q;
    while(!prime(p))p++;
    q=p+1;while(!prime(q))q++;
    let r=q+1;while(!prime(r))r++;
    if(r>x*1.05)throw Error("unexpectedly large gap");
    const s=1-1/(p*q)-1/(p*r);
    B.set(n,Math.log1p(1/(p*q*r*s)));
  }
  // Beyond end: p,q,r > x and s > 1-2/x^2. The target u decreases.
  const t=2**(-end)*u(end),s=1-2*(2**(end+1)/u(end+1))**(-2/3);
  let T=t/s,min=Infinity;
  for (let n=end;n>=start;n--) {
    if(n<=end-15)min=Math.min(min,(B.get(n)-T)*2**n);
    T+=B.get(n);
  }
  if(!(min>0))throw Error("front check failed");
  console.log(name, min);
}
```
