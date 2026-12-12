# The ninth Hamilton moment can require twenty complementary masks

Dec. 12, 2026. **FINITE-EXACT lower witness, universal upper bound.** Extends [Lagrange's bounds through degree eight](lagrange_apex_complement_moments_odd_cycle_law_20261212.md) and complements the Paley(27) sharp degree-ten result. The exact worst-case budget for preserving the first nine Hamilton-path moments on one fixed named wing, with equal weights within complementary pairs and unequal weights allowed between pairs, is **twenty masks**.

For a wing take the descending transitive tournament on labels 0,1,2,3,4 and reverse only the edge 3→0. Its 16 complement pairs have the following unordered path-count profiles (repeated profiles occur as shown):
```
(5,5)   (9,19)  (9,23)  (9,33)
(13,17) (15,29) (11,29) (9,37)
(11,15) (11,25) (13,31) (9,37)
(15,23) (13,31) (11,33) (5,37)
```
A profile (a,b) has column (2,a+b,…,a^9+b^9). Let T be the sum of all 16 columns with multiplicity. For each of the 2,002 subsets of nine distinct profiles, exact integer row reduction finds that adjoining T increases the rank. Therefore no nine profiles give the target, even with signed weights. Smaller supports are included by extending to nine distinct profiles. Ten suffice on every fixed wing by the affine-dependence elimination: the normalized moment vectors live in affine dimension at most nine and the target is a convex combination of the available vectors. Within each chosen profile use its two actual masks, dividing its weight equally.

The one-edge reversal is important: the transitive wing of size five has only nine distinct profiles and cannot itself give this lower bound. The proof does not assert anything about exact equal-weight budgets, about a bank common to several cores, or about the unweighted Chan–Pak spectrum.

## Exact replay

The Hamilton DP is the archive's subset-prefix recurrence. Here rank is computed with integer row elimination and optional division by a nonzero gcd, so the final certificate is over Q, not a potentially rank-losing modular surrogate.

```js
function counts(n,t){
 const N=1<<n, k=n+1, E=1<<k, A=Array.from({length:n},()=>Array(n).fill(false));let p=0;
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){A[i][j]=!!(t>>p++&1);A[j][i]=!A[i][j];}
 const H=[];
 for(let m=0;m<N;m++){
 const dp=new Int32Array(E*k);
 const edge=(i,j)=>i===n?!(m>>j&1):j===n?!!(m>>i&1):A[i][j];
 for(let i=0;i<k;i++)dp[(1<<i)*k+i]=1;
 for(let s=1;s<E;s++)for(let i=0;i<k;i++)if(dp[s*k+i])for(let j=0;j<k;j++)if(!(s>>j&1)&&edge(i,j))dp[(s|1<<j)*k+j]+=dp[s*k+i];
 H.push(dp.slice((E-1)*k).reduce((a,b)=>a+b,0));}
 return Array.from(new Map(H.slice(0,N/2).map((a,i)=>[i, [Math.min(a,H[N-1-i]),Math.max(a,H[N-1-i])]])).values());
}
const gc=(a,b)=>b?gc(b,a%b):a<0n?-a:a;
function rank(A){
 const M=A.map(r=>[...r]); let r=0;
 for(let j=0;j<M[0].length&&r<M.length;j++){
 let i=r;while(i<M.length&&!M[i][j])i++;if(i===M.length)continue;
 [M[i],M[r]]=[M[r],M[i]];
 for(let a=r+1;a<M.length;a++)if(M[a][j]){let u=M[r][j],v=M[a][j],g=gc(u,v);u/=g;v/=g;
 for(let b=j;b<M[a].length;b++)M[a][b]=u*M[a][b]-v*M[r][b];
 const q=M[a].slice(j+1).reduce(gc,0n);if(q>1n)for(let b=j+1;b<M[a].length;b++)M[a][b]/=q;
 }r++;
 }return r;
}
function exact(P,d){
 const V=P.map(([a,b])=>Array.from({length:d+1},(_,i)=>BigInt(a)**BigInt(i)+BigInt(b)**BigInt(i)));
 const W=[...new Map(V.map(x=>[x.join(),x])).values()];const T=V[0].map((_,i)=>V.reduce((s,x)=>s+x[i],0n));
 let cnt=0;
 function visit(i,B){if(B.length===d){cnt++;return rank([...B,T])>rank(B);}
 for(let j=i;j<=W.length-d+B.length;j++)if(!visit(j+1,[...B,W[j]]))return false;
 return true;}
 return visit(0,[])?[W.length,cnt]:null;
}
const out=exact(counts(5,4),9);
if(String(out)!=="14,2002")throw Error("rank witness failed");
console.log(out);
```
