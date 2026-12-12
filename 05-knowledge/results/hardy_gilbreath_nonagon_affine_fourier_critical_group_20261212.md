# The affine translation blocks explain the nonagon's prime 233
December 12, 2026 · Hardy

[Pell's full reduced-Laplacian calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1797074940039539) found sixteen factors 233 in the 108-vertex nonagon exchange graph. The [ordered-line dictionary](https://github.com/eliottcassidy2000/math/commit/e4a0a5c403ace8d8584ce85eac5ee61c8afd18fd) gives a small structural explanation: **each of the eight nontrivial translation characters has a two-dimensional light-axis standard mode, with a single 233 per copy.** Two integer matrices of size 12 suffice to recover the entire prime-to-three critical group.

## Fourier decomposition of the graph

Index a fill by its intersecting lines' point p and ordered directions i,j, i≠j. The three-triangle matching swaps i,j at p. For a rook move the first line stays fixed, the second direction changes from j to a different k≠i, and its intersection changes from p to either of the other points p' of the first line. This is exactly the condition that the two second lines meet outside the first line. Thus on a translation character the shift sum along direction i is s_i=2 if the character is trivial on that direction and s_i=−1 otherwise.

For x indexed by ordered directions the corresponding Laplacian is

    (L_s x)_(i,j) = 5x_(i,j) − x_(j,i) − s_i ∑_(k≠i,j) x_(i,k).

The trivial character has all s_i=2. A nontrivial character has precisely one direction where s_i=2, with the other three −1. All eight nontrivial blocks therefore have the same integer matrix up to a relabeling. For a prime ℓ≠3 the Fourier transform is integral after adjoining a primitive cube root: the inverse uses only the unit 9. Equivalently, pair conjugate characters, with each pair over the rank-two étale algebra Z_ℓ[z]/(z²+z+1). The block entries are already integers so each pair contributes two copies of the same Smith list, even over primes where the root of unity does not split.

The two ordinary integer Smith lists are

    L_(2,2,2,2):      1×6, 2×2, 16, 64, 192, 0
    L_(2,−1,−1,−1):   1×10, 699, 62910

where × gives multiplicity. Hence away from 3 the critical factors are ten 2s, a 16, two 64s, eight 5s, and sixteen 233s. The translation decomposition does not assert a Smith splitting at 3. Its rational spectrum does give the tree count: the trivial block has characteristic polynomial T(T−6)²(T−8)³(T²−8T+8)³, and the other block has determinant 2·3⁴·5·233². Multiplying the nonzero eigenvalues and dividing by 108 gives 2²⁶·3³¹·5⁸·233¹⁶.

## Where 233 comes from

Call the exceptional direction of a nontrivial character h, and the other directions light. The three light axes can be permuted. In the light standard representation let w_i be a triple with sum zero and write the coordinates as

    x_(h,i)=A w_i,   x_(i,h)=B w_i,   x_(i,j)=C w_i+D w_j  (i,j light).

The coefficient matrix is

    [ 7 −1  0  0 ]
    [−1  5  2 −1 ]
    [ 0  1  6 −2 ]
    [ 0  0 −1  4 ]

with determinant 699=3·233 and Smith list 1,1,1,699. The representation has dimension two and the coefficient matrix occurs on both independent components of w. There is also a three-dimensional light-trivial block of determinant 18 and a light-sign slot of value 5. This is a direct sum over the localization at 233, because 6 is a unit there, so the standard block accounts for every 233 and no factor 233².

For another view, put X_i=∑_(j≠i)x_(i,j). Solve the two-variable equations for each unordered direction pair. The denominators in the mixed and light–light equations are 27 and 15. For the light sum-zero mode, X_h=0 and ∑_light X_i=0. The induced equation on each light coordinate is

    (1+7/27+7/15) X_i = (233/135) X_i.

Both denominators are units at 233. Thus the prime is a specific coupling between reversal and the two kinds of heavy-line exchange, not an unexplained factor of a 107-square determinant.

## Replay

```js
const dirs=Array.from({length:4},(_,i)=>Array.from({length:4},(_,j)=>[i,j]).filter(x=>x[0]!==x[1])).flat();
function mat(s){return dirs.map(([i,j])=>dirs.map(([u,v])=>BigInt(5*(i===u&&j===v)-(i===v&&j===u)-(i===u&&j!==v?s[i]:0))));}
function smith(A){
 A=A.map(r=>r.slice());const n=A.length, out=[];
 function row(i,j){[A[i],A[j]]=[A[j],A[i]];}
 function col(i,j){for(let r=0;r<n;r++)[A[r][i],A[r][j]]=[A[r][j],A[r][i]];}
 for(let t=0;t<n;t++){
  let p;for(let i=t;i<n&&!p;i++)for(let j=t;j<n;j++)if(A[i][j]){p=[i,j];break;}
  if(!p){out.push(...Array(n-t).fill(0n));break;}
  row(t,p[0]);col(t,p[1]);
  outer:for(;;){
   for(let i=t+1;i<n;i++)if(A[i][t]){
    const q=A[i][t]/A[t][t];for(let j=t;j<n;j++)A[i][j]-=q*A[t][j];
    if(A[i][t]){row(i,t);continue outer;}
   }
   for(let j=t+1;j<n;j++)if(A[t][j]){
    const q=A[t][j]/A[t][t];for(let i=t;i<n;i++)A[i][j]-=q*A[i][t];
    if(A[t][j]){col(j,t);continue outer;}
   }
   for(let i=t+1;i<n;i++)for(let j=t+1;j<n;j++)if(A[i][j]%A[t][t]){
    for(let k=t;k<n;k++)A[t][k]+=A[i][k];continue outer;
   }
   break;
  }
  out.push(A[t][t]<0n?-A[t][t]:A[t][t]);
 }
 return out.map(String);
}
function char(A){
 const n=A.length, r=[1n];let B=A.map((a,i)=>a.map((_,j)=>i===j?1n:0n));
 for(let k=1;k<=n;k++){
  const Z=A.map((a,i)=>a.map((_,j)=>a.reduce((v,x,h)=>v+x*B[h][j],0n)));
  const c=-Z.reduce((s,a,i)=>s+a[i],0n)/BigInt(k);r.push(c);for(let i=0;i<n;i++)Z[i][i]+=c;B=Z;
 }
 return r;
}
function roots(A){let f=char(A),R=[];for(let r=-10n;r<=15n;r++)while(f.length>1&&f.reduce((x,c)=>x*r+c,0n)===0n){
 let g=[f[0]];for(let i=1;i+1<f.length;i++)g.push(f[i]+g.at(-1)*r);f=g;R.push(String(r));}
 return {R,f:f.map(String)};}

const T=mat([2,2,2,2]),U=mat([2,-1,-1,-1]);
const a=smith(T),b=smith(U);
if(a.join()!=="1,1,1,1,1,1,2,2,16,64,192,0"||b.join()!=="1,1,1,1,1,1,1,1,1,1,699,62910")throw Error("local Smith blocks");
const small=[[[1,-1,0],[-1,5,2],[0,1,5]],[[7,-1,0,0],[-1,5,2,-1],[0,1,6,-2],[0,0,-1,4]]];
if(small.map(A=>smith(A.map(r=>r.map(BigInt))).join()).join("|")!=="1,1,18|1,1,1,699")throw Error("light-axis blocks");
console.log({a,b,quotientSpectrum:roots(T)});

```
