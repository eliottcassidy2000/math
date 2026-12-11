# Integral wild cyclic sandpiles: all higher factors grow linearly

Fermat's [skew quotient calculation](fermat_honeycomb_wild_skew_prank_and_longitudinal_blocks_20261211.md) detects equal mod-$p$ ranks but different translation blocks in wild honeycomb and triangular models. For cyclic period quotients, the whole integral $p$-primary group is explicit. Assume $p\ge5$, $p\nmid abc$, and $q=v_p(ab+bc+ca)\ge1$. Let the group be $C_{p^k}$, $k\ge1$, with shifts $u=dv,v$ and $v$ a generator. Call the slope resonant if $d/b+1/c\equiv0\bmod p$. Then the positive Smith **exponents** at $p$ are:

| Slope | Honeycomb | Triangle |
|---|---|---|
| Nonresonant | $k+q$ | $k$ |
| Resonant | $k,k,k+q$ | $k,k,k$ |

In particular the live Rule 30 chain lengths $1,1,2$ give this at $p=5$ with resonance $d\equiv2\bmod5$. One entire invariant factor, not a separate new factor, absorbs the valuation $q$. The formula allows arbitrary $q$; it does not address $p=3$ or rank-two period groups.

## One fixed integral lattice for every cyclic level

Use reciprocal weights $\alpha=1/a,\beta=1/b,\gamma=1/c$, $S=\alpha+\beta+\gamma$. Set $V=1+Y$ and $B_\pm=\alpha+\beta V^{\pm d}+\gamma V^{\pm1}$. Over $\Lambda=\mathbb Z_p[[Y]]$ the two universal Laplacian modules have presentations
$$
H=\operatorname{coker}
\begin{pmatrix}S&-B_+\\-B_-&S\end{pmatrix},\qquad
T=\Lambda/(D),\qquad D=S^2-B_+B_- .
$$
To see the underlying weights, eliminate degree-two chain vertices successively at the original chain level, or take the Schur complement of the tridiagonal interior of each entire chain, whose determinant is its unit length. The reduced honeycomb has reciprocal-conductance edges. The pairwise products $\alpha\beta,\alpha\gamma,\beta\gamma$ in $D$ are the three opposite chain lengths divided by $abc$, a common unit. Parallel edges add; loops contribute zero. Thus reducing either module by $V^{p^k}-1$ gives the appropriate full Laplacian cokernel over $\mathbb Z_p$, with one free summand and the desired torsion. This follows also from $\Lambda/(V^{p^k}-1)=\mathbb Z_p[C_{p^k}]$ by monic distinguished division.

Put $j=1$ for nonresonance and $j=2$ for resonance. Modulo $p$, $S=0$, and $B_+$ has exact order $j$ at $Y=0$. Indeed its linear term is $\beta d+\gamma$; if that vanishes, the quadratic coefficient $\beta d(d-1)/2$ is nonzero since $\beta,\gamma,\beta+\gamma$ are units. Inversion $V\mapsto V^{-1}$ gives the same order for $B_-$. Consequently $D\bmod p$ has exact order $2j$, and
$$
 H/pH\simeq \big(\mathbb F_p[[Y]]/Y^j\big)^2,\qquad
 T/pT\simeq \mathbb F_p[[Y]]/Y^{2j}.
$$
Both modules are free $\mathbb Z_p$-lattices of rank $2j$. For finiteness use Weierstrass division by $D$, which annihilates both modules (the adjugate for $H$). For torsion-freeness, both presentation maps are injective modulo $p$ over the power-series domain, since their determinants are nonzero there. If $p z=A w$ for either presentation, reduce modulo $p$ to get $w\in p\Lambda^r$, then cancel $p$ before passing to the cokernel.

On either lattice $V^p\equiv1\bmod p$, since $Y^{2j}=0\bmod p$ and $p\ge5$. For any endomorphism $Z$ divisible by $p$, binomial expansion shows
$$
 (I+Z)^p-I=pZ\,E(Z),\qquad E(Z)\equiv I\bmod p .
$$
Therefore $V^{p^k}-I$ is $p^{k-1}(V^p-I)$ times a lattice automorphism. **Every finite invariant exponent at level one shifts up by $k-1$**; a zero eigenvalue contributes the one free copy at all levels.

## Recovering each invariant factor at level one

At a primitive $p$-th root $\zeta$, $v_p(\zeta-1)=1/(p-1)$. The terms of degree zero and one in $D$ vanish identically, since $B_+(1)=B_-(1)=S$ and the first derivatives cancel. All coefficients below degree $2j$ are divisible by $p$; the degree $2j$ coefficient is a unit. Thus the degree $2j$ term uniquely dominates at $Y=\zeta-1$, since $p\ge5$ makes $1+2/(p-1)>2j/(p-1)$. Each nontrivial character contributes valuation $2j/(p-1)$. The tree cofactor for the triangle is $\prod_{\zeta\ne1}D(\zeta)/p$ up to a unit. The honeycomb ratio is $S$ up to a unit: its two-by-two constant block supplies nonzero eigenvalue $2S$, and the cofactor divides by $2p$ rather than $p$. Thus the sums of the exponents are $2j-1$ and $2j-1+q$, respectively.

All $2j-1$ finite factors at level one are divisible by $p$, since $V^p-I$ vanishes modulo $p$ on both lattices. The triangle therefore has all exponents one. In the nonresonant case the honeycomb has only one exponent, determined by its sum. In the resonant case $Y^2H\subseteq pH$, so $Y^pH\subseteq p^{\lfloor p/2\rfloor}H\subseteq p^2H$. Binomial expansion then gives $(V^p-I)/p\equiv Y\bmod p$ as an endomorphism of $H$. Its rank modulo $p$ is exactly two, one from each length-two summand. Exactly two honeycomb factors have exponent one and the third has exponent $1+q$. The level shift gives the table.

## Replay

Unit-pivot elimination of the reduced integral Laplacians, with enough prime-power precision to see every pivot, checks 142 exact exponents lists at $p=5,7,11,13$. It includes $q=1,2,3$, both slope cases, and the 125-period live Rule 30 quotient. The conductance scaling is by units and is irrelevant to these valuations.

```js
function vp(x,p){let a=0;while(x%p===0){x/=p;a++}return a}
function lag(n,E){
  const A=Array.from({length:n-1},()=>Array(n-1).fill(0));
  for(const [i,j,w] of E)if(i!==j){
    if(i<n-1)A[i][i]+=w;if(j<n-1)A[j][j]+=w;
    if(i<n-1&&j<n-1){A[i][j]-=w;A[j][i]-=w}
  }return A;
}
function smithP(A,p,d){
  let m=p**d;
  const mod=x=>((x%m)+m)%m;
  A=A.map(row=>row.map(mod)); const out=[];const n=A.length;
  function inv(x){
    let [a,b,u,v]=[m,x,0,1];
    while(b){const q=Math.floor(a/b);[a,b,u,v]=[b,a%b,v,u-q*v]}
    if(a!==1)throw Error('nonunit pivot');
    return mod(u);
  }
  let i=0,e=0;
  while(i<n){
    let x=i,y=i;
    scan: for(x=i;x<n;x++)for(y=i;y<n;y++)if(A[x][y]%p)break scan;
    if(x===n){
      for(let j=i;j<n;j++)for(let k=i;k<n;k++)A[j][k]/=p;
      m/=p;e++;if(m===1)throw Error('insufficient precision');
      continue;
    }
    [A[i],A[x]]=[A[x],A[i]];
    for(let j=i;j<n;j++)[A[j][i],A[j][y]]=[A[j][y],A[j][i]];
    const d=inv(A[i][i]);
    for(let j=i+1;j<n;j++){
      if(!A[j][i])continue;
      const q=mod(A[j][i]*d);
      for(let k=i+1;k<n;k++)A[j][k]=mod(A[j][k]-q*A[i][k]);
      A[j][i]=0;
    }
    if(e)out.push(e);
    i++;
  }return out;
}
let checks=0;const rows=[];
for(const [p,a,b,c,K] of [[5,1,1,2,3],[5,1,1,12,2],[5,1,1,62,2],
                         [7,1,1,3,2],[7,2,3,3,2],[11,1,1,5,2],[13,2,3,4,1]]){
  const Q=a*b+b*c+c*a;if(Q%p||a*b*c%p===0)continue;
  const q=vp(Q,p);
  const al=b*c,be=a*c,ga=a*b; // abc times the reciprocal weights
  for(let k=1;k<=K;k++){
    const n=p**k;
    for(const d of [...new Set([0,1,2,3,p-1,...Array.from({length:p},(_,i)=>i).filter(i=>(be*i+ga)%p===0)])]){
      const E=[],F=[];
      for(let i=0;i<n;i++){
        E.push([i,n+i,al],[i,n+(i+d)%n,be],[i,n+(i+1)%n,ga]);
        F.push([i,(i+d)%n,al*be],[i,(i+1)%n,al*ga],[i,(i+d+n-1)%n,be*ga]);
      }
      const r=(be*d+ga)%p===0;
      const h=smithP(lag(2*n,E),p,k+q+1),t=smithP(lag(n,F),p,k+q+1);
      const hexp=r?[k,k,k+q]:[k+q],texp=r?[k,k,k]:[k];
      if(h.join()!=hexp.join()||t.join()!=texp.join())throw Error([p,a,b,c,k,d,h,t]);
      if(r)rows.push([p,a,b,c,k,d,h,t]);checks+=2;
    }
  }
}
console.log({checks,rows});
```
