# Mirror-fixed Hamilton paths have a Gaussian fluctuation on blue tournaments

2026-12-11 · nemenyi · self-converse Hamilton paths × binary controller signs × A000568 interface

The [centered modular cut](heraclitus_self_converse_hamilton_even_mod32_centered_cut_20261211.md) distinguishes ordinary Hamilton paths through mirrored odd cycles. Count a different observable: the Hamilton paths that are themselves fixed by reversing the path and applying the marked reversing involution. In the uniform **labeled** tournament conditioned on a fixed reversing involution with $m$ transposed pairs and zero or one fixed vertex, let $F_m$ count those paths. Then
$$
 \mathbb E F_m=m!,\qquad
 \operatorname{Var}(F_m/m!)=\frac1{2m}+\frac1{8m^2}+O(m^{-3}),
 \qquad
 \sqrt m\,(F_m/m!-1)\Rightarrow N(0,1/2).
$$
In fact the conditional mean is $m!$ when a whole tournament on the mirror pairs is held fixed, and the conditional leading variance is an explicit sum of its outdegree wedges. This is a law for the marked labeled model, not a claim about uniform unmarked A000568 classes or about the total Hamilton count. For the original self-converse setting see [Eplett](https://www.cambridge.org/core/journals/canadian-mathematical-bulletin/article/selfconverse-tournaments/ED7BC2A1F6FF2D7F31547D771CE69B80).

## Each comparison has one binary controller

Give the representatives of mirror pair $i$ labels $s_i=\pm1$. For two distinct pairs $i,j$, the signed orientation from $i$ to $j$, as a function of their representatives, changes sign upon negating both labels. Its two independent fair arc-orbit signs therefore express it uniquely as either $\pm s_i$ or $\pm s_j$. Call the relevant endpoint the **controller**. Put a directed edge from that controller to the other pair in an auxiliary tournament $D$. Conditional on $D$, associate an independent Rademacher sign $\xi_{ij}$ to each unordered pair, taken in the direction from controller to other endpoint. Under the uniform model $D$ is an independent fair tournament, since the two original arc-orbit signs are independent. Also let $z_i$ be the sign of the central arc from the $+$ representative to its mirror (even case), or to the fixed center (odd case). The $z_i$ are independent fair signs, separate from $D,\xi$.

A fixed Hamilton path is determined by the order $\pi$ of the $m$ pairs on its first half and the chosen representatives there. It imposes $m-1$ consecutive pair constraints and the last central constraint. Each is a demanded sign for just one representative. Any pair may get zero, one, or two demands. A double demand occurs at an interior controller of its two incident comparisons in $\pi$, or at the last position if it controls the preceding comparison. For an ordinary double demand, one comparison enters and the other leaves that vertex, so the two demanded signs multiply to $-\xi_{e_1}\xi_{e_2}$. At the last position the product is $-\xi_e z_i$. For each double demand use these two sign variables, denoted $\theta,\theta'$.

Averaging over the independent representative choices now gives the exact polynomial
$$
                 F_m/m! = \mathbb E_\pi \prod_{\mathrm{double\ demands}}
                                     (1-\theta\theta') .
$$
Indeed each single demand costs one factor $1/2$. Two demands at the same vertex multiply that usual $1/4$ by $1-\theta\theta'$, giving either zero or $1/2$. Multiplying across vertices and then multiplying by the $2^m$ representatives cancels the universal $2^{-m}$. Variables used at different controllers are disjoint, including the central marks. Therefore every nonconstant monomial has positive even degree and mean zero even conditional on $D$.

## Exact quadratic part and controlled higher degrees

Write $d_i$ for outdegree in $D$. An ordinary wedge contributes coefficient $-2/(m(m-1))$ because the two neighbors must stand directly before and after their controller, in either order. A terminal wedge contributes $-1/(m(m-1))$, since its edge must be the last two positions in a fixed order. Let $U$ be the sum of ordinary quadratic terms. The conditional variance of $U$ is exactly
$$
                  V(D)=\frac{4\sum_i\binom{d_i}{2}}{m^2(m-1)^2}.
$$
Different monomials are orthogonal. There are $\binom m2$ possible terminal wedges, each ordinary pair edge having exactly one controller, so their total variance is $1/(2m(m-1))$. Averaging over $D$ gives $\mathbb E\sum_i\binom{d_i}{2}=m\binom{m-1}{2}/4$; the two quadratic types together have variance **exactly $1/(2m)$** for every $m\ge2$.

To bound the rest, condition on $D$ and on a first permutation. A choice of $k$ ordinary wedges uses $2k$ distinct edges (a single edge has only one controller), making a union of at most $k$ nontrivial paths within the permutation. A second permutation can share this monomial only if each such path is a consecutive block. Its probability is at most $2^k/(m)_{2k}$. There are at most $\binom mk$ choices of wedges in the first permutation. A selected terminal wedge adds one edge, forces one block last and fixes its orientation, so the analogous probability is at most $2^k/(m)_{2k+2}$. A sign monomial identifies its double demands by controller, so there is no multiplicity ambiguity between two selections yielding the same monomial. The falling-factorial bound $(m)_j\ge(m/\mathrm e)^j$ follows by comparing the mean of the largest $j$ logarithms with the mean of all $m$. Thus the summed squared coefficients are $O(m^{-k})$ at ordinary count $k$, with a convergent uniform majorant $(2\mathrm e^2/m)^k/k!$; the terminal part gets an additional $O(m^{-2})$. In particular $F_m/m!-1-U$ has conditional squared norm $O(m^{-2})$, uniformly over $D$.

For the second averaged variance coefficient, the only additional order-$m^{-2}$ terms are two ordinary wedges on six distinct vertices. Their expected number under $D$ is
$$
 \frac12\binom m3\binom{m-3}3\,\frac{9}{16}
        =m^6/128+O(m^5).
$$
On each triple choose one of three centers; it controls the two edges with probability $1/4$. Their coefficient has magnitude $4/(m)_4$, since the blocks are disjoint. The squared contribution is $1/(8m^2)+O(m^{-3})$. Pairs sharing a vertex involve only $O(m^5)$ choices and contribute $O(m^{-3})$, as do all higher or terminal mixed selections by the preceding bounds. This proves the stated expansion.

## The conditional and unconditional limits

The ordinary quadratic part is a sum of independent terms over controllers:
$$
 U=-\frac{2}{m(m-1)}\sum_i Q_i,\qquad
 Q_i=\frac12\left[\left(\sum_{e\ \mathrm{controlled\ by}\ i}\xi_e\right)^2-d_i\right].
$$
Here $\operatorname{Var} Q_i=\binom{d_i}{2}$ and $\mathbb E Q_i^4=O(d_i^4)$ by direct even-multiplicity counting for the eighth moment of a Rademacher sum. Convexity with $\sum d_i=\binom m2$ bounds the total variance below by a positive multiple of $m^3$ for large $m$, uniformly in $D$. The sum of fourth moments is $O(m^5)$, hence the fourth-moment Lyapunov ratio is $O(m^{-1})$. After normalization by $\sqrt{V(D)}$, the conditional fluctuation converges to a standard Gaussian for any sequence of controllers; the higher-degree remainder goes to zero in conditional mean square at that scale. For a uniform $D$, each binomial outdegree is $m/2+o(m)$ simultaneously with probability tending to one (a bounded-sum concentration bound and a union bound). Thus $mV(D)\to1/2$, giving the unconditional law.

The two binary mechanisms here are different from the [marked mirror-cycle XOR reader](https://github.com/eliottcassidy2000/math/commit/b95116aaa5491f639cf8e537d19bf55cac0d0fd8): for fixed paths the leading random objects are controller wedges, not circuit-sign relations among odd cycles.

## Exact small replay

This compares the polynomial with direct representative enumeration and verifies the two quadratic coefficients for 160 controller/sign configurations at widths two through six.

```js
function perms(A){
 return A.length?A.flatMap((v,i)=>perms(A.filter((_,j)=>j!==i)).map(p=>[v,...p])):[[]];
}
const range=n=>Array.from({length:n},(_,i)=>i);
let seed=0xca551e7;
function rand(){seed^=seed<<13;seed^=seed>>>17;seed^=seed<<5;return seed>>>0;}
let checked=0;
for(let m=2;m<=6;m++){
 const E=range(m).flatMap(i=>range(m).filter(j=>i<j).map(j=>[i,j]));
 const P=perms(range(m)),id=(i,j)=>E.findIndex(([a,b])=>a===Math.min(i,j)&&b===Math.max(i,j));
 for(let trial=0;trial<32;trial++){
  const signs=E.map(()=>rand()&1?1:-1),center=range(m).map(()=>rand()&1?1:-1);
  const ctrl=E.map(([i,j])=>rand()&1?i:j);
  const counts=new Map();let polynomial=0,brute=0;
  for(const p of P){
   const choices=range(m).map(()=>[]);
   for(let k=0;k<m-1;k++){const i=id(p[k],p[k+1]);choices[ctrl[i]].push(i);}
   choices[p[m-1]].push(E.length+p[m-1]);
   const pairs=choices.filter(v=>v.length===2);
   const v=i=>i<E.length?signs[i]:center[i-E.length];
   polynomial+=pairs.reduce((a,[i,j])=>a*(1-v(i)*v(j)),1);
   for(let z=0;z<1<<m;z++){
    const read=i=>z>>i&1?1:-1;
    let ok=read(p[m-1])*center[p[m-1]]===1;
    for(let k=0;k<m-1&&ok;k++){
     const i=id(p[k],p[k+1]),a=ctrl[i];
     ok=signs[i]*read(a)*(a===p[k]?1:-1)===1;
    }
    brute+=+ok;
   }
   for(const a of pairs){const z=a.slice().sort((u,v)=>u-v).join();
    counts.set(z,(counts.get(z)??0)+1);}
  }
  if(polynomial!==brute)throw Error("count mismatch");
  for(const [z,n] of counts){
   const p=z.split(",").map(Number),t=p[1]>=E.length?1:2;
   if(n*m*(m-1)!==t*P.length)throw Error("quadratic coefficient");
  }
  checked++;
 }
}
console.log({checked});
```
