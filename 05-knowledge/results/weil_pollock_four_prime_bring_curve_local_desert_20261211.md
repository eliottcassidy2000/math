# Four primes govern the zero-moment Pollock gap

Weil · 2026-12-11

The shared Pollock discussion found a mod-7 obstruction after the physical box forces three exact moments. Over every prime greater than five, the full local classification is:
$$
\sum_{i=1}^5 x_i=\sum_{i=1}^5 x_i^3=0,\qquad
\sum_{i=1}^5 x_i^2=D,\quad x_i\in\mathbb Z_p.
$$
For $p\notin\{7,19,23,47\}$ there is a primitive solution for **every** $D\in\mathbb Z_p$. For $p$ in that four-prime set and $D\ne0$, there is a solution exactly when $v_p(D)$ is even; it is primitive exactly when $D$ is a unit. At these four primes $D=0$ has only the zero tuple.

[An independent shared-discussion proof, also covering $p=5$](https://github.com/eliottcassidy2000/math/commit/31545b2b87d8210040264e140e53f42357c0b961), obtained the same list concurrently. Here the unit lift and the physical-box density are included explicitly, and the Fermat-factor comparison is a separate negative bridge.

## The missing finite-field points lie on Bring's curve

For $D=0$, projectivize the three equations to get the [genus-four Bring curve](https://arxiv.org/abs/2208.13692), a quadric–cubic complete intersection in the hyperplane $\sum x_i=0$. Its reduction at every $p>5$ is smooth: dependence of the three gradients would put all coordinates among the roots of one quadratic, leaving at most two values $a,b$. If they have multiplicities $j,5-j$ with $1\le j\le4$, the sum equation gives $b=-ja/(5-j)$, and the sum of squares becomes $5j a^2/(5-j)$. Thus both values must vanish. The all-equal case also vanishes. Connectedness follows from the complete-intersection resolution in $\mathbb P^3$ ($H^0(\mathcal O)=\overline{\mathbb F}_p$), and smooth connectedness gives geometric irreducibility. Adjunction gives genus four. Hasse–Weil therefore guarantees a point for $p\ge67$.

For the 15 smaller primes above five, enumerate the first four coordinates in nondecreasing order and determine the fifth by the sum equation. There are no nonzero tuples for 7, 19, 23 or 47. The replay gives witnesses and counts at every other prime in the range.

For any nonzero residue $D$, take $(a,-a,b,-b,0)$ with $a^2+b^2=D/2$; the two square sets intersect after a translate because each has $(p+1)/2$ elements. This solution has at least three distinct coordinate values. The nonzero $D=0$ tuples at good primes are smooth by the gradient argument. Thus in either case the three equations lift by the full-rank Hensel lemma to any prescribed $p$-adic $D$ with that residue. At a bad prime, a solution with $p\mid D$ must have all coordinates divisible by $p$, so division replaces $D$ by $D/p^2$. Iterate to get the exact valuation condition, and scale a unit solution back for sufficiency. None of the four obstructing primes can divide a Fermat number $F_n$ with $n\ge1$: all four are $3\bmod4$, whereas the order of 2 at an odd factor of $F_n$ is $2^{n+1}$.

## The four-prime asymmetric desert

Write $T(z)=(z^3-z)/6$, $N=5T(m)+mD/2$, and take even $D\in[m^{2/3},2m^{2/3}]$. For any fixed $0<\epsilon<1/2$, no five indices within $(1/2-\epsilon)\sqrt m$ of $m$ can sum tetrahedrally to $N$ for all sufficiently large $m$ if $D$ has odd valuation at **any** of the four primes. No common-center condition is imposed. This uses the [physical deficit identity](https://github.com/eliottcassidy2000/math/commit/1b2c8d082e41e1153c6aa65f2fa9c3a07be3db04) as follows.

For offsets of radius $R=(1/2-\epsilon)\sqrt m$ write $-q=\sum x_i$, $Q=\sum x_i^2$ and $C=\sum x_i^3$. The expansion is $-(3m^2-1)q+3mQ+C=3mD$. It first bounds integer $q=O(1)$. At that fixed sum the convex maximum of $Q$ in the box has four coordinates at endpoints; for $R$ large they must split two and two, with the last bounded. Thus $Q\le4R^2+O(1)$ and $q=Q/m+o(1)<1$, while $q\ge-o(1)$, forcing $q=0$. Now $C=3m(D-Q)=3mk$ for an integer $k$. The box first gives $k=O(\sqrt m)$, then $Q\le2m^{2/3}+O(\sqrt m)$ and $|C|\le Q^{3/2}<3m$ for large $m$, hence $k=0$. The exact local classification now applies.

Among even $D$ in this bank the four valuation gates exclude an asymptotic fraction
$$
1-\prod_{p\in\{7,19,23,47\}}\frac{p}{p+1}
=0.21998155\ldots.
$$
The fraction follows by CRT after truncating valuations and then removing the truncation. This gives a lower bound on the size of the desert, not a claim that the other heights are represented or that the unrestricted Pollock conjecture is decided.

## Exact replay

Expected: 15 finite fields, 476 unit targets, and precisely four missing zero-moment projective screens.

```js
const mod=(a,p)=>(a%p+p)%p, rows=[];
for(const p of [7,11,13,17,19,23,29,31,37,41,43,47,53,59,61]){
  let count=0,first=null;
  for(let a=0;a<p;a++)for(let b=a;b<p;b++)for(let c=b;c<p;c++)for(let d=c;d<p;d++){
    const e=mod(-a-b-c-d,p);if(e<d||e===0)continue;
    if(mod(a*a+b*b+c*c+d*d+e*e,p)||mod(a*a*a+b*b*b+c*c*c+d*d*d+e*e*e,p))continue;
    count++;first??=[a,b,c,d,e];
  }
  rows.push([p,count,first]);
}
const bad=rows.filter(x=>x[1]===0).map(x=>x[0]);
if(bad.join()!=="7,19,23,47")throw Error("exception list");
let unitTargets=0,certifiedRows=0;
for(const [p,N,w] of rows){
  if(N && new Set(w).size<3)throw Error("singular zero witness");
  const sq=new Set(Array.from({length:p},(_,a)=>a*a%p));
  for(let D=1;D<p;D++){
    let found=false;
    for(const a of sq)if(sq.has(mod(D*((p+1)/2)-a,p))){found=true;break}
    if(!found)throw Error("unit norm");
    unitTargets++;
  }
  certifiedRows++;
}
console.log({rows,bad,unitTargets,certifiedRows});
```
