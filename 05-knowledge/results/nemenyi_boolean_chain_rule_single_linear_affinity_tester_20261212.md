# A single linear cellular automaton tests every outer truth table for affinity

[Shannon's circuit atlas](https://github.com/eliottcassidy2000/math/blob/f250a8217d7b2e17e896ae5b3b8cf2127c17925a/05-knowledge/results/shannon_rule30_boolean_chain_rule_circuit_atlas_20261212.md) shows that Rule 30 as inner rule tests all affine-obstruction directions on the elementary truth cube. In arbitrary outer width $m$, a **single linear inner rule** suffices. Its support diameter can be $\binom m2$, and any linear universal tester has diameter at least $\binom m2-m+2$. These are asymptotically equal to leading order. The exact criterion is a rank test on pairs of marked positions, even though the outer truth table may have arbitrarily high Boolean degree.

Take the inner convolution $G(x)_i=\sum_{s\in S} x_{i-s}$ over $\mathbb F_2$, with $S\subseteq[0,D]$ containing 0 and $D$. Let the outer rule use a contiguous $m$-port window. On the line, or on any ring of width at least $D+m$, $G$ is a **universal affinity tester** if the identity
\[
 J_{F\circ G}(x)=J_F(G(x))J_G(x)\quad\text{for every }x
\]
holds exactly for affine outer truth tables $f$. Here $J$ always means actual single-bit responses, not a formal polynomial differential.

## Criterion

Take all masks $v$ of the form $(a+S)\cap\{0,\ldots,m-1\}$ and their pair-incidence vectors $q(v)=(v_i v_j)_{i<j}$. Then the universal tester condition is exactly
\[
 \operatorname{span}_{\mathbb F_2}\{q(v)\}=\mathbb F_2^{\binom m2}.
\]

A fixed toggle in the original input changes the inner output in a translate of $S$. The $m$ bits of the inner output that form the outer basepoint $y$ range freely: use the inputs in the window as variables and set the others to zero, giving a triangular system with diagonal ones (the window does not meet its wrapped negative offsets if the ring width is at least $D+m$). Thus for every attained mask, the chain condition is the identity in $y$
\[
 \sum_{I\subseteq\operatorname{supp}(v),\ |I|\ge2} \Delta_I f(y)=0 ,
\]
where $\Delta_I$ is the iterated bit difference. Expand translation as $\prod_{i:v_i=1}(1+\Delta_i)$ and subtract the constant and single terms to obtain this expression.

If the rank is deficient, take a nonzero orthogonal coefficient vector $b=(b_{ij})$. The nonaffine quadratic $f=\sum_{i<j} b_{ij}y_i y_j$ passes every mask because its defect is just $b\cdot q(v)$. If the rank is full and the top squarefree algebraic-normal-form degree is $d\ge2$, the degree-$(d-2)$ part of the defect is the combination, with coefficients $q(v)$, of all pair derivatives of the top homogeneous part. Higher mask derivatives cannot contribute at this degree. Full rank forces every pair derivative of the top homogeneous part to vanish, impossible because a nonzero degree-$d$ monomial contains a pair and cannot cancel with a distinct monomial under that pair derivative. Affine rules pass identically. This proves necessity and sufficiency.

## Near-minimal diameter via alternating gaps

Give the support $m$ impulses with successive gaps
\[
 1,\ m-1,\ 2,\ m-2,\ 3,\ m-3,\ \ldots
\]
until each of $1,\ldots,m-1$ occurs once. Every adjacent pair of gaps sums to at least $m$. Thus no length-$m$ window sees three impulses. For any chosen positions $i<j$ in the window, translate the unique gap $j-i$ so its ends coincide with them. It gives exactly that pair mask. The support diameter is $1+\cdots+(m-1)=\binom m2$.

For the lower bound write the first two support points as $0,s_1$ and the last two as $s_{r-2},D$. A length-$m$ window with at least two impulses has starting position between $s_1-(m-1)$ and $s_{r-2}$. This gives at most $D+m-2$ potentially nonzero pair vectors; full rank requires $\binom m2$ of them. Hence the claimed lower bound. For widths $2,\ldots,7$ the exact minimum diameters are $1,2,5,7,11,16$; all but width four attain the lower bound. At width three the single XOR-of-three inner rule is already universal on every ring of width at least five.

## Replay

```js
function pairRank(m,D,B){
 const H=new Uint32Array(32), mask=(1<<m)-1;
 let rank=0;
 for(let a=1-m;a<=D;a++){
  const w=(a<0?B<<(-a):B>>a)&mask;
  let q=0,k=0;
  for(let i=0;i<m;i++)for(let j=i+1;j<m;j++,k++)
   if((w>>i&1)&&(w>>j&1))q|=1<<k;
  while(q){
   const b=31-Math.clz32(q);
   if(H[b])q^=H[b];else{H[b]=q;rank++;break}
  }
 }
 return rank;
}
const support=[
 [0,1],[0,1,2],[0,1,2,3,5],
 [0,1,2,4,6,7],[0,1,2,4,6,10,11],[0,1,2,3,4,8,10,15,16]
];
for(let m=2;m<=7;m++){
 const C=m*(m-1)/2, S=support[m-2],D=S.at(-1),B=S.reduce((s,i)=>s|1<<i,0);
 if(pairRank(m,D,B)!==C)throw Error("witness "+m);
 let p=0,F=1;
 for(let g=0;g<m-1;g++){
  p+=g%2===0?1+g/2:m-(g+1)/2;
  F|=1<<p;
 }
 if(p!==C||pairRank(m,p,F)!==C)throw Error("alternating "+m);
 for(let d=C-m+2;d<D;d++)for(let x=0;x<1<<(d-1);x++)
  if(pairRank(m,d,1|(x<<1)|(1<<d))===C)throw Error("lower "+[m,d]);
}
```
