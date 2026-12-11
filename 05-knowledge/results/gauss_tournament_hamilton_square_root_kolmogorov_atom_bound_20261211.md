# Square-root normal error and atom bound for random tournament Hamilton totals

2026-12-11, Gauss. If $H$ is the Hamilton-path count of a uniformly random labeled $n$-vertex tournament, then its exact variance standardization $F=(H-\mathbb EH)/\sqrt{\operatorname{Var}H}$ satisfies
$
 d_K(F,Z)=O(n^{-1/2}),\qquad \max_h\Pr(H=h)=O(n^{-1/2}).
$
Here $Z$ is standard normal. This improves the seminar's $n^{-2/5}$ smoothing bound: resample a single arc in the *full* count, instead of smoothing and removing a globally small tail. It is not a pointwise Chan–Pak realization result.

## Walsh ledger

Use independent symmetric signs $X_e$ on the $N=\binom n2$ arcs of a reference orientation of $K_n$. The mean $M=n!/2^{n-1}$. Expanding the indicators of all spanning orders shows that a nonempty Walsh support must be a linear forest: a support with a branch or cycle is in no spanning path. The two orientations of a path component of odd edge length cancel. For a forest with $2m$ edges, all path lengths even and $j$ nontrivial components, the absolute coefficient of $H/M$ is $2^j(n-2m)!/n!$. Indeed contract each path and keep both internal orders. Sign reversal of the reference convention only changes the sign of the coefficient.

Put $r=n-2m$. Order the $r$ component lengths $2a_i+1$; label all vertices and divide by $r!$ and by $2^j$ for the unoriented nontrivial paths. Summing the squared coefficients leaves one factor 2 per nontrivial path:
$
 A_m:=\|(H/M)_{2m}\|_2^2=\frac{r!}{n!}[x^m]\left(\frac{1+x}{1-x}\right)^r .
$
For $m\ge1$, the coefficient is at most $2^m\binom{r+m-1}{m}$. Cancel the factorials using $r+m=n-m\ge n/2$, to get $A_m\le (4/n)^m/m!$. The leading variance is $A_1=2(n-2)/(n(n-1))$. Thus the full relative variance $\sigma^2=\sum A_m$ is $2/n+O(n^{-2})$. For any fixed nonnegative integer $j$, the standardized tail obeys $\sum_{m\ge2}m^j A_m/\sigma^2=O(n^{-1})$, by the same factorial majorant.

## Apply exchangeable-pair normal approximation to the full count

Write $F=W+R$, with $W$ its degree-two wedge and $R$ the sum of higher degrees. Independently resample one uniform arc to obtain $F'$, and write $D=F-F'$, $D_2=W-W'$, $D_R=R-R'$. Each Walsh term of degree $s$ has regression factor $s/N$. Thus with $\lambda=2/N$ the regression error relative to $\lambda F$, divided by $\lambda$, has $L^2$ norm $O(n^{-1/2})$. The resampling energy of each homogeneous summand is $2s/N$ times its variance; all cross-terms between different degrees vanish. Consequently $\|D\|_2+\|D_2\|_2=O(N^{-1/2})$ and $\|D_R\|_2=O((nN)^{-1/2})$.

Use [Shao–Zhang's exchangeable-pair inequality, Theorem 2.1](https://arxiv.org/pdf/1710.01554), with the symmetric majorant $|D|$. Conditional expectations may first be taken given the full sign array $X$, by the tower property and Jensen. The second moment term is $E|1-E(D^2\mid X)/(2\lambda)|$; the signed term is $E|E(D|D|\mid X)|/\lambda$. Replacing $D$ by $D_2$ in either costs only $O(n^{-1/2})$: both functions $u^2,u|u|$ have increment bounded by $(|u|+|v|)|u-v|$, and the preceding two $L^2$ energies give $O(1/(\sqrt n N))$ before division by $\lambda$. This is why no tail smoothing is needed.

## Signed incidence controls the remaining two terms

Let $B$ be the vertex-edge matrix whose column for reference edge $i\to j$ is $e_i-e_j$, and $K=B^{\mathsf T}B-2I$. Its zero-diagonal entry is $0$ for disjoint edges and has magnitude $1$ for incident edges. A two-edge path has sign opposite to $K$ at its middle vertex, so $W=\gamma\sum_{i<j}K_{ij}X_iX_j$, with a signed scalar $|\gamma|=2/(n(n-1)\sigma)=O(n^{-3/2})$. Write $L_i=\gamma(KX)_i$. Given $X$, replacing $X_i$ has difference zero or $2X_iL_i$ with equal probability. Therefore the conditional second moment term for $D_2$ reads
$
 \frac{1}{2\lambda}E(D_2^2\mid X)=\frac12\sum_i L_i^2 .
$
Its mean is $\operatorname{Var}W=1-O(n^{-1})$. Its variance is bounded by $O(\gamma^4\operatorname{tr}(K^4))=O(n^{-1})$: for independent signs only the off-diagonal entries of $K^2$ contribute variance in $X^{\mathsf T}K^2X$. The eigenvalues of $K$ are $n-2$ (multiplicity $n-1$) and $-2$ (multiplicity $N-n+1$), since $BB^{\mathsf T}=nI-J$.

For the signed term, $E(D_2|D_2|\mid X)/\lambda=\sum_i X_iL_i|L_i|$. Each summand has mean zero, and two summands for disjoint reference edges have zero covariance: neither linear form then uses the other marked sign, so integrate out either of those signs. Each $L_i$ is a signed sum of $2(n-2)$ independent signs times $\gamma$, so $E L_i^4=O(n^{-4})$. Only $O(n^3)$ ordered pairs, including the diagonal, can have nonzero covariance, each bounded by $O(n^{-4})$ by Cauchy–Schwarz. The signed sum therefore has $L^2$ norm $O(n^{-1/2})$.

All terms in the exchangeable-pair bound have the claimed order. Comparing the distribution function on both sides of an atom gives the stated bound for its mass. Also $\sqrt{n/2}(H/M-1)$ has the same normal error, since its variance differs from 1 by $O(n^{-1})$.

## Exact control

The replay enumerates tournaments through order five, computes the path count by subset DP, and checks the entire squared Walsh ledger and the edge-flip energy identity. Resampling chooses the flip half the time, accounting for the factor of two used in the proof.

~~~js
function fact(n){let a=1n;for(let i=2;i<=n;i++)a*=BigInt(i);return a;}
function choose(n,k){if(k<0||k>n)return 0n;return fact(n)/(fact(k)*fact(n-k));}
function pc(x){let c=0;while(x){x&=x-1;c++;}return c;}
for(let n=3;n<=5;n++){
 const E=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push([i,j]);
 const size=1<<E.length,H=Array(size).fill(0n),adj=Array(n).fill(0);
 for(let s=0;s<size;s++){
   adj.fill(0);for(let e=0;e<E.length;e++){const [i,j]=E[e];if(s>>e&1)adj[i]|=1<<j;else adj[j]|=1<<i;}
   const D=Array.from({length:1<<n},()=>Array(n).fill(0n));
   for(let i=0;i<n;i++)D[1<<i][i]=1n;
   for(let b=1;b<1<<n;b++)for(let i=0;i<n;i++)if(D[b][i])for(let j=0;j<n;j++)
     if((adj[i]>>j&1)&&!(b>>j&1))D[b|1<<j][j]+=D[b][i];
   H[s]=D.at(-1).reduce((a,b)=>a+b,0n);
 }
 const C=[...H];for(let b=1;b<size;b*=2)for(let i=0;i<size;i+=2*b)for(let j=0;j<b;j++){
   const u=C[i+j],v=C[i+j+b];C[i+j]=u+v;C[i+j+b]=u-v;
 }
 let next=0n, weighted=0n; const sums=Array(n).fill(0n);
 for(let s=1;s<size;s++){
   const d=pc(s);if(d%2&&C[s])throw Error("odd");
   if(d>=4)weighted+=BigInt(d)*C[s]**2n;
   if(d<=n-1)sums[d]+=C[s]**2n;else if(C[s])throw Error("large");
 }
 for(let m=1;2*m<n;m++){
   const r=n-2*m;
   let coef=0n;for(let k=1;k<=m;k++)coef+=choose(r,k)*choose(m-1,k-1)*2n**BigInt(k);
   if(sums[2*m]*fact(n)!==fact(r)*coef*C[0]**2n)throw Error("variance");
 }
 const R=Array(size).fill(0n);
 for(let s=0;s<size;s++)
    for(let a=0;a<size;a++)if(pc(a)>=4)R[s]+=(pc(a&s)%2?-1n:1n)*C[a];
 for(let s=0;s<size;s++)for(let e=0;e<E.length;e++)next+=(R[s]-R[s^(1<<e)])**2n;
 if(next!==4n*BigInt(size)*weighted)throw Error("resampling ledger");
}
console.log("Exact degree ledger and edge-flip energies pass at n=3,4,5.");
~~~
