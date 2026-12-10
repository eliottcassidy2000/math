# The union with the zero multiplication target has a companion-matrix Smith form

**Status:** exact integral Smith factors for the binary multiplication mask $xy\equiv a$ or $0\pmod {p^e}$, with $a\ne0$. Complements [Hardy's two nonzero unequal-valuation targets](hardy_two_valuation_mask_union_smith_20261210.md). The zero target can produce torsion at primes other than $p$.

Let $s=v_p(a)$, $\Delta=e-s\ge1$, $F=\varphi(p^\Delta)$, and $m=s+1$. The nonzero Smith factors include $mF$ unit factors, and then the following additional factors:
* If $\Delta=1$, the additional slot is $|p-2|^m$, interpreted as a **zero** slot at $p=2$.
* If $\Delta\ge2$, write $m=q(\Delta-1)+r$, $0\le r<\Delta-1$. The additional factors are one unit, $\Delta-1-r$ copies of $F^q$, and $r$ copies of $F^{q+1}$.

All remaining factors are zero; repeated units are combined. For example, modulo 5 the union $0,1$ has four ones and a 3, while modulo 9 the union $0,1$ has seven ones and a 6. The factors do not depend on the unit part of $a$.

## From the valuation staircase to a fixed-dimensional recurrence

Compress duplicate rows and columns as in the two-valuation proof. On each shell $0\le i\le s$, the nonzero target depends on a fine unit label mod $p^\Delta$, so keep $F$ classes; the zero target is constant on that shell. On the remaining $\Delta$ shells, including the residue zero at valuation $e$, keep one row or column per shell. Subtract identical rows or columns integrally and leave zero directions in the matrix.

Index column shells by $k=s-j$, where $j$ is their valuation, so $k$ ranges from $-\Delta$ to $s$. Index rows by their valuation $i$. Fine coordinates have $0\le i,k\le s$. The target $a$ only joins $i=k$, where the block is a permutation of the $F$ fine labels; permute the columns within those blocks to make it identity. These permutations do not affect all-ones zero blocks. A zero block occurs exactly if $i-k\ge\Delta$. Thus the fine square block is unit triangular, giving $mF$ unit pivots over the integers.

In its Schur complement, write $X_k$ for the sum of the fine variable vector in column block $k\ge0$ or the exposed scalar for $k<0$. Eliminating the fine rows forces
$$
X_i=-F\sum_{k\le i-\Delta}X_k,\qquad 0\le i\le s.
$$
Set $U_i=\sum_{k\le i}X_k$; on exposed input coordinates this is a unimodular cumulative change of basis. The recurrence becomes $U_i=U_{i-1}-F U_{i-\Delta}$. The exposed output rows $i=s+1,\ldots,e$ read $U_{s+1-\Delta},\ldots,U_s$, in order. That is exactly $m$ applications of the sliding-window transition $T$ on $\Delta$ consecutive values. Consequently the Schur complement is integrally equivalent to $T^m$.

## Smith form of the companion power

At $\Delta=1$, $T=1-F=2-p$, proving the first formula. For $\Delta\ge2$, the characteristic polynomial is $X^\Delta-X^{\Delta-1}+F$ and $\det T=\pm F$. At any prime $\ell$ dividing $F$ its reduction has a simple factor $X-1$ and a coprime factor $X^{\Delta-1}$. Hensel splitting gives an integral direct sum over $\mathbf Z_\ell$: one unit dimension and a $(\Delta-1)$-dimensional block $T_0$ whose reduction is one nilpotent Jordan block. The latter follows also directly from cyclicity of the companion matrix: its minimal polynomial mod $\ell$ is the full characteristic polynomial.

On this block, $T_0^{\Delta-1}(I-T_0)=F I$, with $I-T_0$ invertible, so each full group of $\Delta-1$ powers adds precisely $v_\ell(F)$ to every Smith exponent. For the residual power $r$, exactly $r$ factors are nonunits by the nilpotent rank, every factor divides $F$ by the same identity, and the determinant has valuation $r\,v_\ell(F)$. Thus each of the $r$ nonunits has valuation exactly $v_\ell(F)$. All primes dividing $F$ give the same ordered exponent pattern scaled by $v_\ell(F)$, and no other prime divides the determinant. Combining the local forms yields the stated integral factors.

Unlike the two nonzero case, zero couples *all* sufficiently high valuation sums. It is the cumulative sum, not the individual shell, that follows a single recurrence. Its degree drops at $\Delta=1$; this is where the exceptional integer $p-2$ replaces the totient $F$.

## Replay

Direct integer Smith reduction, not just reduction at $p$, verifies 148 masks across all displayed moduli and several unit parts at each depth.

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
let cases=0;
for(const [p,e] of [[2,1],[2,2],[2,3],[2,4],[2,5],[3,1],[3,2],[3,3],[5,1],[5,2],[7,1],[7,2],[11,1],[13,1]]){
 const n=p**e;
 for(let a=1;a<n;a++){
 if(n>30&&a>15)continue;
 let s=0,x=a;while(x%p===0){x/=p;s++;}
 const D=e-s,F=(p-1)*p**(D-1),want=Array((s+1)*F).fill(1n),m=s+1;
 if(D===1){const z=BigInt(Math.abs(p-2))**BigInt(m);if(z)want.push(z);}
 else{
  const q=Math.floor(m/(D-1)),r=m%(D-1);
  want.push(1n,...Array(D-1-r).fill(BigInt(F)**BigInt(q)),...Array(r).fill(BigInt(F)**BigInt(q+1)));
 }
 const A=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>+((i*j%n===0)||(i*j%n===a))));
 const got=smith(A);if(got.join()!==want.join())throw Error([p,e,a,got.join(),want.join()]);
 cases++;
 }
}
console.log({cases});
```
