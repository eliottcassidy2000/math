# Any union with one nonzero target per valuation has only p-primary torsion

**Status:** exact rational rank and exact Smith form after inverting $p$, for arbitrarily many targets modulo $p^e$. Extends the [two unequal nonzero targets](hardy_two_valuation_mask_union_smith_20261210.md). It does not classify the remaining $p$-primary powers, and it genuinely excludes a zero target.

Let $T\subseteq\{0,\ldots,e-1\}$ be the valuations used by the target set, with **one nonzero target of each listed valuation**. Write $M$ for its binary multiplication mask. Put $\Phi_n=\varphi(p^n)$ for $n\ge1$ and $\Phi_0=0$. For each $n$ with $T\cap[0,e-n]$ nonempty let $t_n$ be its maximum. Then
$$
\operatorname{rank} M=
\sum_{\substack{1\le n\le e\\T\cap[0,e-n]\ne\varnothing}}
 (t_n+1)(\Phi_n-\Phi_{n-1}).
$$
Over $\mathbf Z[1/p]$ the matrix is equivalent to that many ones and zeros otherwise. Consequently its rank is the same over every field of characteristic different from $p$, including the primes dividing $p-1$, and all nonzero integer Smith factors are powers of $p$. The formula is independent of every target unit part. It also holds for a weighted sum of such masks with coefficients that are units in $\mathbf Z[1/p]$.

For example valuations $0,1,2$ mod 8 give rank 7 in characteristic zero and at every odd prime, whatever the odd target and the unit part of the valuation-one target. In the presence of 0 the conclusion can fail, as in [the zero-target companion form](multiplication_mask_union_zero_smith_companion_20261210.md), where mod 5 the union $\{0,1\}$ has 3-torsion.

## Split only the p-power fibers

Work over $R=\mathbf Z[1/p]$. Write $G_n=(\mathbf Z/p^n)^\times$. A shell of valuation $i<e$ has its unit addresses in $G_{e-i}$; the row or column for the actual residue zero is unused. For $n\ge2$, reduction $G_n\to G_{n-1}$ has fibers of size $p$. The module of functions on $G_n$ decomposes equivariantly as the pullback from $G_{n-1}$ plus the kernel $W_n$ of summing on those fibers: the projection onto the pullback is fiber averaging by $1/p$. Define $W_1$ to be the full function space on $G_1$. Iterating gives a common decomposition into contributions $W_n$ of dimensions $\Phi_n-\Phi_{n-1}$, with the smaller levels embedded by pullback. This is integral after inverting $p$; it does not require decomposing further into multiplicative characters or dividing by $p-1$. Unit multiplication and inversion preserve each level.

For a target of valuation $t$, the only nonzero shell blocks have $i+j=t$. In such a block first sum the column function from $G_{e-j}$ onto $G_{e-t}$, then apply the permutation given by inversion and that target's unit part, and pull back to $G_{e-i}$. On the contribution $W_n$ this kills the block if $n>e-t$. Otherwise the summation has multiplicity $p^i$, and the remaining map is a permutation automorphism of $W_n$. In particular no targets mix different levels.

Fix $n$. If none survives, this whole level is zero. Otherwise the last valuation $t_n$ is the highest shell sum with a contribution. On the row/column shells $0,\ldots,t_n$, order the columns by $t_n-j$. The top target contributes invertible diagonal blocks on $i=t_n-j$ because its only multiplicity is a power of the inverted prime. All smaller valuations lie strictly above that block diagonal. This is an invertible square block of rank $(t_n+1)\dim W_n$. Every shell beyond it is unused. Summing levels proves the formula and the localized Smith claim.

This separates two mechanisms for three or more targets: distinct valuations prevent **foreign-prime** cancellation in the diagonal filtration, but the powers at the modulus prime may still need a genuinely integral calculation of the competing paths.

## Replay

Direct integer Smith elimination checks the rank and absence of foreign-prime torsion in 203 masks, including 58 unions with at least three distinct valuations. Expected: `{ cases: 203, triples: 58 }`.

```js
function smith(A){
 let n=A.length,k=0,out=[];
 A=A.map(r=>r.map(BigInt));
 const sr=(i,j)=>[A[i],A[j]]=[A[j],A[i]];
 const sc=(i,j)=>{for(let r=0;r<n;r++)[A[r][i],A[r][j]]=[A[r][j],A[r][i]];};
 const ra=(i,j,q)=>{for(let c=0;c<n;c++)A[i][c]+=q*A[j][c];};
 const ca=(i,j,q)=>{for(let r=0;r<n;r++)A[r][i]+=q*A[r][j];};
 for(;k<n;k++){
  let found=false;
  for(let i=k;i<n&&!found;i++)for(let j=k;j<n;j++)if(A[i][j]){sr(i,k);sc(j,k);found=true;break;}
  if(!found)break;
  reduce:while(true){
   for(let i=k+1;i<n;i++)if(A[i][k]){
    ra(i,k,-(A[i][k]/A[k][k]));if(A[i][k])sr(i,k);continue reduce;
   }
   for(let j=k+1;j<n;j++)if(A[k][j]){
    ca(j,k,-(A[k][j]/A[k][k]));if(A[k][j])sc(j,k);continue reduce;
   }
   for(let i=k+1;i<n;i++)for(let j=k+1;j<n;j++)if(A[i][j]%A[k][k]){ra(k,i,1n);continue reduce;}
   break;
  }
  out.push(A[k][k]<0n?-A[k][k]:A[k][k]);
 }
 return out;
}
const phi=(p,n)=>n?((p-1)*p**(n-1)):0;
let seed=325789,cases=0,triples=0;
const random=n=>((seed=(Math.imul(seed,1664525)+1013904223)>>>0)%n);
for(const [p,e,N] of [[2,3,40],[2,4,60],[2,5,40],[3,3,40],[3,4,15],[5,3,8]]){
 const n=p**e;
 for(let z=0;z<N;z++){
  const mask=z===0?(1<<e)-1:1+random((1<<e)-1),a=[],ts=[];
  for(let t=0;t<e;t++)if(mask>>t&1){
   let unit=1+random(p**(e-t)-1);
   if(unit%p===0)unit++;
   a.push(unit*p**t);ts.push(t);
  }
  if(a.length>=3)triples++;
  const expected=Array.from({length:e},(_,i)=>{
   const h=i+1,q=ts.filter(t=>t<=e-h).at(-1);
   return q===undefined?0:(q+1)*(phi(p,h)-phi(p,h-1));
  }).reduce((a,b)=>a+b,0);
  const got=smith(Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>+a.includes(i*j%n))));
  if(got.length!==expected)throw Error([p,e,a,expected,got.length]);
  for(let d of got){while(d%BigInt(p)===0n)d/=BigInt(p);if(d!==1n)throw Error([p,e,a,"other torsion"]);}
  cases++;
 }
}
console.log({cases,triples});
```
