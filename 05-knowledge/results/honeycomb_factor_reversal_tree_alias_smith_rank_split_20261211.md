# Tree-homometric necklaces can differ by half the period in Smith rank

[Riemann's tree-homometric factor reversals](riemann_necklace_four_leg_tree_homometry_and_tail_invariant_20261211.md) preserve all cyclic spanning-tree counts. The Smith factors can nevertheless separate them strongly: **eight arms suffice for a persistent tree-count alias whose 5-generator counts differ by $n/2$ on a cyclic quotient of order $n$**. In the same product construction with only two binomial factors (four arms), this mechanism cannot work: at every prime-to-period prime where all lengths are units, the entire local Smith lists agree character by character.

## Smith data at a tame prime see the individual phase-zero sets

Let $p\nmid n\prod_j\ell_j$. Suppress the degree-two vertices over $\mathbb Z_p$, which is legal since the chain-interior determinants are the lengths. Extend scalars to a finite unramified ring containing all $n$-th roots of unity. Fourier decomposition is now integral since $n$ is a unit. At a root $\zeta$ the presentation block is
$$
 \begin{pmatrix} W&-P(\zeta)\\-P(\zeta^{-1})&W\end{pmatrix},\qquad
 P(z)=\sum_j z^{s_j}/\ell_j,\quad W=P(1).
$$
If $W$ is a unit, the determinant determines the nonunit Smith data of each block by one unit pivot. If $W$ vanishes modulo $p$, the generator count is
$$
 \operatorname{rank}_p K=2\,\#\{\zeta^n=1:\overline{P}(\zeta)=0\}-1
$$
with roots in the residue-field closure. Indeed the two off-diagonal entries independently determine the two-dimensional block's nullity, inversion permutes the characters, and there is one free Laplacian mode. Unramified extension does not change the count.

Suppose $P=A B$ with $A,B$ binomials of unit coefficients. Reversing a factor means $F(z)\mapsto z^hF(z^{-1})$, where $h$ is its exponent gap after removing its initial monomial. If $W$ is not a unit, assume without loss that $A(1)$ vanishes modulo $p$. Then $\overline{A}(\zeta)=0$ exactly when $\zeta^h=1$. At a lift of prime-to-$p$ order this condition holds exactly, not just modulo $p$. Thus the valuations of $A(\zeta)$ and $A(\zeta^{-1})$ are equal for every $\zeta$, both equal to $v_p(A(1))$ when the condition holds and zero otherwise. Reversing $A$ preserves both off-diagonal valuations; reversing $B$ exchanges them. The minimum entry valuation and the determinant valuation of each block are therefore unchanged, giving its complete Smith list (including the common free mode at the trivial character). The determinant is itself unchanged by factor reversal. This proves the two-factor assertion under the stated tame assumptions; it does not cover primes dividing lengths or the period.

## Three factors separate the zero sets

For any odd positive $L$ not divisible by 5, take the conductance polynomials
$$
 A=1+z^2/4,\quad B=1+z^L/3,\quad C=1+z^{5L}/8,\qquad
 P=ABC,\quad P'=AB(z^{5L}+1/8).
$$
The eight positions (subset sums of $2,L,5L$) are distinct. They generate the integer line, since $\gcd(2,L)=1$. Every coefficient is the reciprocal of a positive integer length, and reversing the last factor permutes the eight lengths. Thus $\prod_j\ell_j$ and $W$ are the same, and $P(z)P(z^{-1})=P'(z)P'(z^{-1})$. Riemann's tree identity gives equal counts at **every** order.

Now use $p=5$, $n=4L$. The factor $A$ vanishes exactly on $\zeta^2=1$, a set of size two. Modulo 5, both $B$ and $C$ vanish exactly on $\zeta^L=2$: their coefficients $1/3,1/8$ both reduce to two and $\zeta^{5L}=\zeta^L$ on these fourth-root phases. Reversing $C$ replaces its zero set by $\zeta^L=3=2^{-1}$, disjoint from the original one. Both phase sets have size $L$ and are disjoint from $\zeta^2=1$. Also $W\equiv0\bmod5$ because $A(1)\equiv0\bmod5$. Hence $P$ and $P'$ have $2+L$ and $2+2L$ zero characters respectively. Their critical 5-ranks are $3+2L$ and $3+4L$, even though their entire tree sequences coincide. Already at order four the ranks are five and seven.

The invariant distinguishes overlapping **zero sets** rather than total vanishing multiplicities; the latter are exactly what the autocorrelation keeps fixed. No minimality claim is made for general non-product four- or six-arm aliases.

## Replay

The mixed current construction retains one potential and seven independent currents per cyclic cell, eliminating all chain interiors by unit operations even at primes dividing lengths. Ground one potential to get an integral square matrix. Below the rank is computed directly modulo 5 on that matrix, and 56 equal tree counts are checked by exact determinant elimination independently of the spectral proof.

```js
function det(A){
  if(!A.length)return 1n;
  const n=A.length;let prev=1n,sign=1n;
  for(let i=0;i<n-1;i++){
    if(!A[i][i]){
       let j=i+1;while(j<n&&!A[j][i])j++;
       if(j===n)throw Error("zero pivot column");
       [A[i],A[j]]=[A[j],A[i]];sign=-sign;
     }
     const q=A[i][i];
    for(let j=i+1;j<n;j++)for(let k=i+1;k<n;k++){
      const x=A[j][k]*q-A[j][i]*A[i][k];
      if(x%prev)throw Error("division");
      A[j][k]=x/prev;
    }prev=q;
  }
  return sign*A[n-1][n-1];
}
function gram(n,L,D){
  const r=L.length,M=Array.from({length:r*n},()=>Array(r*n).fill(0));
  function mix(i,j,x){M[i][j]+=x;M[j][i]+=x}
  for(let i=0;i<n;i++){
    for(let a=1;a<r;a++){
      mix(i,a*n+i,1);mix((i+D[a])%n,a*n+i,-1);
      M[a*n+i][a*n+i]-=L[a]+L[0];
      for(let b=1;b<a;b++)mix(a*n+i,b*n+i,-L[0]);
    }
  }
  M.splice(n-1,1);for(const R of M)R.splice(n-1,1);return M;
}

function fixtures(L,rev){
  let W=[[0,1]];
  for(const [s,b,c] of [[2,1,4],[L,1,3],[5*L,rev?8:1,rev?1:8]]){
    W=W.flatMap(([a,k])=>[[a,k*b],[a+s,k*c]]);
  }
  W.sort(([a],[b])=>a-b);
  if(new Set(W.map(([s])=>s)).size!==8)throw Error("collision");
  return [W.map(([,l])=>l),W.map(([s])=>s)];
}
function rank(A,p){
  const mod=x=>((x%p)+p)%p;
  A=A.map(row=>row.map(mod));let k=0,n=A.length;
  for(let c=0;c<n;c++){
    let i=k;while(i<n&&!A[i][c])i++;
    if(i===n)continue;
    [A[k],A[i]]=[A[i],A[k]];
    let inv=1;while(inv*A[k][c]%p!==1)inv++;
    for(let i=k+1;i<n;i++)if(A[i][c]){
      const v=mod(inv*A[i][c]);
      for(let j=c;j<n;j++)A[i][j]=mod(A[i][j]-v*A[k][j]);
    }k++;
  }
  return k;
}
let rankChecks=0,treeChecks=0;
for(const L of [1,3,7,9,11,13,17,19]){
  const A=fixtures(L,false),B=fixtures(L,true),n=4*L;
  for(const [data,want] of [[A,3+2*L],[B,3+4*L]]){
    const X=gram(n,...data);
    if(X.length-rank(X,5)!==want)throw Error("5-rank");
    rankChecks++;
  }
  for(let m=1;m<=7;m++){
    let u=det(gram(m,...A).map(r=>r.map(BigInt)));
    let v=det(gram(m,...B).map(r=>r.map(BigInt)));
    if(u!==v||u===0n)throw Error("tree count");
    treeChecks++;
  }
}
console.log({rankChecks,treeChecks});
```
