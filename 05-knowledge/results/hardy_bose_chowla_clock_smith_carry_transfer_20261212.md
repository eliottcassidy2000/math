# The Bose–Chowla clock's Smith spectrum is a two-state carry count

Hadamard's [clock census](./hadamard_erdos19_degree9_clock_macrocosm_82_90_20261212.md) separates the $80$-clock trace geometry from the four charts at $86$. Associate to any clock ruler $S$ its square binary translate-incidence matrix $A_{ij}=1_{j-i\in S}$. This is an incidence readout, not a tournament adjacency matrix. Its Smith factors measure recovery over residue rings even if the row and column labels are both forgotten.

**Theorem.** For the normalized Bose–Chowla trace ruler, put $q=p^e$ for odd prime $p$, $N=q^2-1$, $U=p(p+1)/2$ and $V=p(p-1)/2$. Every integer Smith factor of $A$ is a power of $p$. If $m_h$ counts factors equal to $p^h$, then
```
sum_h m_h z^h = tr( [[U,V*z],[V,U*z]]^e ) - 1 - q*z^e.
```
In particular the rank modulo $p$ is $U^e-1$, and the $80\times80$ matrix has 35 ones, 18 threes and 27 nines. The matrix is invertible modulo 2. No general formula for non-trace Sidon clocks is asserted.

## Proof

Use $G=\mathbb F_{q^2}^{\times}$, $H=\mathbb F_q^{\times}$ and $S=\{x:\operatorname{Tr}_{q^2/q}(x)=1\}$. A ratio $g\notin H$ occurs exactly once: the two equations `Tr(y)=Tr(gy)=1` have independent linear forms and a unique nonzero solution. A nonidentity $g\in H$ never occurs. Thus $AA^{\mathsf T}=q I+J-B$, with $J$ all ones and $B$ the indicator of same $H$-coset. The complex eigenvalues of the Gram matrix are $q^2$ once, $1$ with multiplicity $q$, and $q$ with multiplicity $N-q-1$. Hence `|det A|=q^(q(q-1)/2)`, and there is no torsion at other primes.

Over the unramified extension of `Z_p` containing the $N$th roots of unity, the multiplicative Fourier transform is integrally invertible because $p\nmid N$. It splits $A$ into the character sums $S(\chi)=\sum_{x\in S}\chi(x)$ (or their indexing inverses). Passing to this unramified ring does not change valuations of Smith factors. Write $\chi=\omega^{-a}$, $0\le a<N$, with $\omega$ the Teichmüller character. The trivial character gives $S(1)=q$. If $\chi\ne1$ but its restriction to $H$ is trivial, the Gram eigenvalue 1 gives $S(\chi)S(\chi^{-1})=1$, so each is a $p$-unit.

For $r=a\bmod(q-1)\ne0$, split the canonical Gauss sum over $\mathbb F_{q^2}$ by trace to `F_q`. The trace-zero fiber contributes zero since it is one $H$-orbit after excluding 0; each nonzero fiber is a scalar translate of the trace-one fiber. Thus the Gauss sum is $S(\omega^{-a})$ times the Gauss sum over `F_q` with restricted character `omega_q^(-r)`. By the classical digit-sum formula ([Pál, Theorem 8.6](https://msp.org/ant/2010/4-5/ant-v4-n5-p.pdf#page=45)), the difference of their normalized $p$-adic valuations is
```
(s_p(a) - s_p(r))/(p-1).
```

Write $a=i+qj$ with $e$ digits each for $i,j$. For $r\ne0$, this valuation is the number of carries when adding $i,j$ in base $p$ with the highest carry returned to the lowest digit. Indeed the output is $i+j-(q-1)c$ where $c$ is the seam carry; the unique choice in this case is $r\in[1,q-2]$. Summing the digit equations gives exactly the displayed valuation. Incoming carry 0 has $U$ digit pairs with no outgoing carry, $V$ with one; incoming 1 has (V,U), respectively. Return to the initial carry by taking the trace of the transfer matrix.

There are three exceptions to clean up. The all-zero input contributes 1 in the trace and must be removed, since the principal character instead has valuation $e$. The all-maximal input contributes $z^e$ and must be removed, since $a=N$ is not indexed; this removal cancels the insertion for the principal character. Finally the $q$ pairs $i+j=q-1$ have all-zero and all-one carry histories: remove their $qz^e$ terms, keeping their $q$ actual unit factors. This proves the formula.

## Literal matrices and the first post-gap transition

Direct elimination modulo $p^{e+1}$ on `[u dot v = 1]` for all nonzero vectors in `F_q^2` reproduces the counts below. This is a literal row/column relabeling of translate incidence: the trace pairing identifies all nonzero linear forms with the nonzero scalar multipliers (with inverses indexing the translates).

| q | Multiplicities from valuation zero up |
|---:|:---|
| 3 | 5, 3 |
| 5 | 14, 10 |
| 7 | 27, 21 |
| 9 | 35, 18, 27 |
| 11 | 65, 55 |
| 13 | 90, 78 |
| 25 | 224, 200, 200 |
| 27 | 215, 162, 162, 189 |

For Hadamard's four canonical order-86 charts, integer Bareiss elimination gives respective absolute determinants
```
55181756196205680614901926867020530369
38087899533919544385939273615950269569
61796453727507507624253158209794099077
33923118844606838625332880602261744403
```
Thus all four are invertible mod 2 but their translate-incidence matrices are already distinguished by the determinant, even under independent row and column relabeling or transpose. The next check is whether non-trace relative-difference boards with the same Gram matrix can actually differ in individual carry counts; the Gram argument alone cannot identify the separate valuations of inverse-character partners.

### Replay (JavaScript)

```js
function mod(x,q){return ((x%q)+q)%q}
function field(p,e,f){
 const q=p**e,m=Array.from({length:q},()=>new Uint16Array(q));
 function digs(x,k){const a=[];while(k--){a.push(x%p);x=Math.floor(x/p)}return a}
 const d=Array.from({length:q},(_,x)=>digs(x,e));
 for(let a=0;a<q;a++)for(let b=0;b<q;b++){
  const t=Array(2*e-1).fill(0);
  for(let i=0;i<e;i++)for(let j=0;j<e;j++)t[i+j]+=d[a][i]*d[b][j];
  for(let k=t.length-1;k>=e;k--)for(let i=0;i<e;i++)t[k-e+i]-=t[k]*f[i];
  m[a][b]=t.slice(0,e).reduce((s,z,i)=>s+mod(z,p)*p**i,0);
 }
 for(let a=1;a<q;a++)if(m[a].includes(0,1))throw Error("not a field");
 return {q,m,d};
}
function census(A,p,e){
 let n=A.length,P=p**(e+1),out=[];
 for(let k=0;k<=e;k++){
  let r=0,inv=new Int32Array(P);
  for(let u=1;u<P;u++)if(u%p)for(let v=1;v<P;v++)if(u*v%P===1){inv[u]=v;break}
  for(;r<n;r++){
   let i=r,j=r;
   search:for(;i<n;i++)for(j=r;j<n;j++)if(inv[A[i][j]])break search;
   if(i===n)break;
   [A[i],A[r]]=[A[r],A[i]];
   if(j!==r)for(let h=r;h<n;h++)[A[h][j],A[h][r]]=[A[h][r],A[h][j]];
   const u=inv[A[r][r]];
   for(let h=r+1;h<n;h++)if(A[h][r]){
    const c=A[h][r]*u%P;
    for(let v=r+1;v<n;v++)A[h][v]=mod(A[h][v]-c*A[r][v],P);
    A[h][r]=0;
   }
  }
  out.push(r);
  A=A.slice(r).map(row=>row.slice(r).map(v=>{if(v%p)throw Error("nondivisible");return v/p}));
  n-=r;P/=p;
 }
 if(n)throw Error("residual");
 return out;
}
for(const [p,e,f] of [[3,1,[0]],[5,1,[0]],[7,1,[0]],[11,1,[0]],[13,1,[0]],[3,2,[1,0]],[5,2,[2,0]],[3,3,[1,2,0]]]){
 const {q,m,d}=field(p,e,f),N=q*q-1;
 const plus1=(a,b)=>d[a].every((z,i)=>(z+d[b][i])%p===+(i===0));
 const A=Array.from({length:N},(_,i)=>Uint16Array.from({length:N},(_,j)=>+plus1(m[(i+1)%q][(j+1)%q],m[Math.floor((i+1)/q)][Math.floor((j+1)/q)])));
 const sum=x=>{let s=0;for(;x;x=Math.floor(x/p))s+=x%p;return s};
 const expect=Array(e+1).fill(0);expect[e]++;
 for(let a=1;a<N;a++){const r=a%(q-1);expect[r?(sum(a)-sum(r))/(p-1):0]++}
 const got=census(A,p,e);
 if(String(expect)!==String(got))throw Error([q,expect,got]);
 console.log(q,got);
}
```

The order-86 determinant calculation uses the four sets in the linked census, filling each row by cyclic shift. This fraction-free replay returns the absolute determinant:

```js
function rulerDet(S, n) {
 const a=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>BigInt(S.includes((j-i+n)%n))));
 let old=1n;
 for(let k=0;k<n-1;k++){
  let i=k;while(i<n&&!a[i][k])i++;
  if(i===n)return 0n;
  if(i!==k)[a[i],a[k]]=[a[k],a[i]];
  const pivot=a[k][k];
  for(i=k+1;i<n;i++){
   for(let j=k+1;j<n;j++){
    const numerator=a[i][j]*pivot-a[i][k]*a[k][j];
    if(numerator%old)throw Error("nonintegral Bareiss pivot");
    a[i][j]=numerator/old;
   }
   a[i][k]=0n;
  }
  old=pivot;
 }
 const v=a[n-1][n-1];return v<0n?-v:v;
}
```
