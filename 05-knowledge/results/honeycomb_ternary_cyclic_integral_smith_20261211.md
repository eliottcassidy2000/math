# The exceptional ternary cyclic sandpile factors

This closes the $p=3$ gap in the [integral cyclic unit-length calculation](rule30_honeycomb_integral_wild_cyclic_smith_20261211.md). Take positive lengths $a,b,c$, all units at 3, with
$$
 q=v_3(ab+bc+ca)\ge1,\qquad w=v_3(a+b+c).
$$
The period is $3^k$, $k\ge1$, and the shifts are $u=dv,v$ with $v$ a generator. Necessarily the three reciprocal weights are equal modulo 3, so $w\ge1$ and the resonant case is $d\equiv2\bmod3$. The complete positive 3-primary Smith exponent lists are:

| Case | Honeycomb | Triangle |
|---|---|---|
| Nonresonant, all $k$ | $k+q$ | $k$ |
| Resonant, $k=1$ | $1,w,w+q$ | $w,w+1$ |
| Resonant, $k\ge2$ | $k,k+w-1,k+w+q-1$ | $k-1,k+w-1,k+w$ |

Thus the three-site triangular quotient really loses one generator. At every higher level the generator counts match, but the factors do not: the smallest triangle factor lags by one exponent, and the largest honeycomb factor is ahead by $q-1$. These formulas concern cyclic quotients with unit lengths. Nonunit lengths and rank-two quotients are separate questions.

## Universal presentations

As in the earlier note, use $\alpha=1/a,\beta=1/b,\gamma=1/c$, $S=\alpha+\beta+\gamma$, $P=\alpha\beta+\alpha\gamma+\beta\gamma$, and $V=1+Y$. Over $\Lambda=\mathbb Z_3[[Y]]$ write $D=S^2-B_+B_-$, where $B_\pm=\alpha+\beta V^{\pm d}+\gamma V^{\pm1}$. The universal triangle module is $\Lambda/(D)$; the universal honeycomb module $H$ is presented by the matrix with diagonal $S$ and off-diagonals $-B_+,-B_-$. Their quotients by $V^{3^k}-1$ are full Laplacian cokernels. Chain elimination and common-unit scaling preserve the local torsion. In particular $v_3(S)=q,v_3(P)=w$.

The nonresonant proof is unchanged: $D$ has exact order two modulo 3, both lattices have rank two, $V^3=1$ modulo 3, and the root-of-unity valuation at level one gives totals 1 and $1+q$ for the sole finite factors. The binomial step multiplies the presentation endomorphism by 3 times a unit for each higher level.

Now suppose resonance holds. Both universal lattices have rank four by the same division and torsion-freeness argument, and $H/3H$ is the sum of two length-two $Y$-chains. In particular $V^3=1\bmod3$ on $H$, so all three finite honeycomb exponents increase by one per level, already from level one. On the triangle full lattice $V^3\ne1\bmod3$: it is instead the augmentation ideal that gives a uniform level step.

## The triangle augmentation removes the threshold

Let $L=\Lambda/(D/Y)$, a free rank-three lattice. Multiplication by $Y$ embeds $L$ as the augmentation kernel of $\Lambda/(D)$; $D$ has zero constant and linear terms. At level $k$, the critical group is
$$
 L\big/\big((V^{3^k}-1)/Y\big)L.
$$
Indeed the full augmentation quotient is still free of rank one, and the finite subgroup in the kernel is the displayed quotient by the image of $V^{3^k}-1$. Modulo 3, $Y^3=0$ on $L$, so $V^3-1\in3\operatorname{End}(L)$. For $j\ge2$,
$$
 \Phi_{3^j}(V)=(V^{3^{j-1}}-1)^2+3(V^{3^{j-1}}-1)+3
$$
is 3 times an automorphism of $L$. The three-site triangle is a complete graph with common weight $P$, since the three different shift differences all represent its one undirected direction. Its reduced matrix is $P\begin{pmatrix}2&-1\\-1&2\end{pmatrix}$: exponents $w,w+1$, with a unit slot of exponent zero in the rank-three presentation. Each higher factor of $(V^{3^k}-1)/Y$ adds one to **all three** entries, including the unit slot.

## The three-site honeycomb, without a symbolic Smith search

Its two parts have three vertices each, with all cross edges and circulant weights $\alpha,\beta,\gamma$. Write the cross operator as $B$ and its transpose as $B^\mathsf T$. At the two nonconstant characters, the block determinant is $3P$; at the constant character the nonzero eigenvalue is $2S$. Thus the tree cofactor has valuation $1+2w+q$. The full mod-3 Laplacian has rank two, because all cross weights agree and $S=0\bmod3$; the critical group has exactly three positive exponents.

First, $\min(q,w)=1$. Write $\alpha=\gamma+3A$, $\beta=\gamma+3B_0$. Then
$$
 S/3\equiv\gamma+A+B_0,\qquad P/3\equiv\gamma(\gamma-A-B_0)\pmod3,
$$
which cannot both vanish. To find the largest invariant exponent, solve for the voltages of a source $(s,t)$ with zero total and $m=\sum s=-\sum t$. One solution with zero total potential is
$$
 u=\frac{Ss+Bt}{3P}+\frac{m}{6S}\mathbf1,\qquad
 v=\frac{St+B^\mathsf T s}{3P}-\frac{m}{6S}\mathbf1 .
$$
The constant terms are the solution on the constant antisymmetric direction; the numerators have mean zero and use the adjugate on nonconstant directions. Set a root in the second part and subtract its voltage from all other voltages. The columns of the inverse reduced Laplacian are exactly these rooted potentials for unit sources at the nonroot vertices balanced at the root. Their denominators have valuation at most $\max(1+q,1+w)=q+w$, since 2 is a unit.

For a source in the first part, $m=1$; a first-part voltage minus the root has the form $N/(3P)+1/(3S)$ with $N\equiv-2\gamma\equiv\gamma\bmod3$. If $q\ne w$, the term with the larger denominator valuation dominates. If $q=w=1$, the numerator over the common scaled denominator (after removing the 3 from $S,P$) is a unit:
$$
 N(S/3)+P/3\equiv2\gamma^2\ne0\bmod3.
$$
The largest exponent is therefore $q+w$; equivalently, this is the least power of 3 that clears the inverse matrix's denominators.

The two smaller exponents sum to $1+w$. If $q>1$, then $w=1$ and both equal one. If $q=1$, the three-by-three principal minor on two first-part vertices and one nonroot second-part vertex equals $S(S^2-e^2-f^2)$, with $e,f$ unit cross weights. Its valuation is exactly one. The reduced five-by-five matrix has two unit factors, so this minor forces its first positive exponent to be one. The remaining exponent is $w$. This gives the three-site list and the honeycomb's all-level shift gives the rest.

## Replay

The modular unit-pivot check below verifies 552 lists, including both slope types, slopes with different lifts modulo 9 and larger periods, and examples where either $q$ or $w$ exceeds one.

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

let checks=0;
function check(a,b,c,K,slopes){
  const al=b*c,be=a*c,ga=a*b,S=al+be+ga;
  if(a*b*c%3===0||S%3)return;
  const P=al*be+al*ga+be*ga,q=vp(S,3),w=vp(P,3);
  if(Math.min(q,w)!==1)throw Error("min");
  for(let k=1;k<=K;k++)for(const d of slopes(k)){
    const n=3**k;const E=[],F=[];
    for(let i=0;i<n;i++){
      E.push([i,n+i,al],[i,n+(i+d)%n,be],[i,n+(i+1)%n,ga]);
      F.push([i,(i+d)%n,al*be],[i,(i+1)%n,al*ga],[i,(i+d+n-1)%n,be*ga]);
    }
    const h=smithP(lag(2*n,E),3,k+q+w+1),t=smithP(lag(n,F),3,k+q+w+1);
    const r=d%3===2;
    const he=r?[k,k+w-1,k+w+q-1]:[k+q];
    const te=r?(k===1?[w,w+1]:[k-1,k+w-1,k+w]):[k];
    if(h.join()!==he.join() || t.join()!==te.join())throw Error([a,b,c,k,d,h,t,he,te]);
    checks+=2;
  }
}
for(let a=1;a<=10;a++)for(let b=1;b<=a;b++)for(let c=1;c<=b;c++)
  check(a,b,c,2,k=>k===1?[0,1,2]:[0,1,2,5,8]);
for(const [a,b,c] of [[1,1,1],[10,4,1],[10,10,7]])check(a,b,c,4,k=>[0,2,3**k-1]);
console.log({checks});
```
