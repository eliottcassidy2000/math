# Mersenne-width simplex seams expose the square of Boolean incidence

The [dyadic-width seam](https://github.com/eliottcassidy2000/math/blob/62c762d49a26d7b1784411b9805401f3ed0f4831/research/gilbreath_pascal_simplex_cut_boolean_up_operator_smith_20261214.md) reduces to repeated Boolean up-operators. Removing exactly 2^a−1 of the final integer simplex levels goes one step further. For 1≤a≤m, let v=m−a and let U denote multiplication by the sum of the v square-zero high-bit generators. Then the integer matrix of the Mersenne-width cut is equivalent to
```
(2^a−2) copies of U   ⊕   I_(2^v)   ⊕   U² .
```
This includes a=1 (the usual width-one cut) with a different but equivalent presentation, and a=m (rank one).

After reflecting rows as before, put P_L=∏_(b<a)(1+x_b), P_H=∏_(b≥a)(1+x_b), and X_L=∏_(b<a)x_b. The surviving multiplier is P_L(P_H−1)+X_L: the sole allowed low-only mask is the all-low-bits mask. Multiplication by P_L^(-1) preserves X_L since every positive-degree low monomial annihilates it. The same high-bit triangular substitution then gives U plus multiplication by X_L. Low multiplication by X_L takes 1 to X_L and kills every other low monomial. The other 2^a−2 low basis monomials yield isolated copies of U. The paired basis (1,X_L) gives the coupled block [[U,0],[I,U]]. Swap the block rows to [[I,U],[U,0]], then subtract U times the first block row from the second and clear the upper off-diagonal by column operations. Its presentation is I ⊕ (−U²).

From degree t to t+2, U² is twice the two-rank inclusion matrix: either order of the two added elements gives the same monomial. By [Wilson's diagonal form](https://www.sciencedirect.com/science/article/pii/S0195669813800467), every such block has nonzero diagonal entries (s+2−i)(s+1−i) of multiplicity binom(v,i)−binom(v,i−1), for s=min(t,v−2−t) and 0≤i≤s. The adjacent blocks of U have the formula from the first seam proof. This determines the entire Smith form prime by prime. Since consecutive integers are coprime, the largest primary exponent for any prime comes from the largest admissible integer factor, floor(v/2)+1, among the two-rank blocks. Thus for every prime power p^e≥2 the first high-bit count carrying a p^e primary factor is v=2p^e−2, one bit earlier than the single-operator boundary when compared at the same v. For instance with a=2 and v=4, the width-three cut contains a 3-primary factor, whereas the width-four cut at the same m has none. The reduction classifies an integer observer and does not give a prime-wall bound.

There is a useful geometric interpretation: all but two low shapes are isolated; the empty low shape and completely occupied low shape couple through an identity. The second-step incidence comes from eliminating that pair. The higher-dimensional carry-free simplex flattening remains valid unchanged.

## Exact replay

Compare prime valuations of this presentation and Smith elimination on all 28 boards with 1≤a≤m≤7.

```js

function smith(B){
 const A=B.map(r=>r.map(BigInt)),n=A.length,F=[];
 for(let t=0;t<n;t++){
  let i=t,j=t;while(i<n){j=t;while(j<n&&!A[i][j])j++;if(j<n)break;i++;}
  if(i===n)break;
  [A[i],A[t]]=[A[t],A[i]];for(let r=0;r<n;r++)[A[r][j],A[r][t]]=[A[r][t],A[r][j]];
  for(;;){
   let found=false;
   for(let r=t+1;r<n;r++)if(A[r][t]){
    let q=A[r][t]/A[t][t];for(let s=t;s<n;s++)A[r][s]-=q*A[t][s];
    if(A[r][t])[A[r],A[t]]=[A[t],A[r]];found=true;break;
   }
   if(found)continue;
   for(let s=t+1;s<n;s++)if(A[t][s]){
    let q=A[t][s]/A[t][t];for(let r=t;r<n;r++)A[r][s]-=q*A[r][t];
    if(A[t][s])for(let r=t;r<n;r++)[A[r][s],A[r][t]]=[A[r][t],A[r][s]];
    found=true;break;
   }
   if(found)continue;
   for(let r=t+1;r<n&&!found;r++)for(let s=t+1;s<n;s++)if(A[r][s]%A[t][t]){
    for(let u=t;u<n;u++)A[t][u]+=A[r][u];found=true;break;
   }
   if(!found)break;
  }
  F.push(Number(A[t][t]<0n?-A[t][t]:A[t][t]));
 }
 return F;
}
function mat(R){return Array.from({length:R+1},(_,i)=>Array.from({length:R+1},(_,j)=>Number(!(i&j)&&i+j<=R)))}

function choose(n,k){if(k<0||k>n)return 0;let c=1;for(let j=1;j<=k;j++)c=c*(n-j+1)/j;return Math.round(c);}
function predicted(m,a){const v=m-a,A=1<<a,terms=[];for(let j=1;j<=Math.ceil(v/2);j++)terms.push(...Array(A*(choose(v,Math.floor(v/2)-j)+choose(v,Math.ceil(v/2)-j))).fill(j));return terms;}
function vp(j,p){let a=0;while(j%p===0){a++;j/=p;}return a;}
function diagPower(n,b){let ret=[];if(!b)return Array(1<<n).fill(1);
for(let t=0;t+b<=n;t++){const s=Math.min(t,n-b-t);for(let i=0;i<=s;i++)ret.push(...Array(choose(n,i)-choose(n,i-1)).fill(b===2?2*choose(s+2-i,2):s+1-i));}return ret;}
let rep=0;
for(let m=1;m<=7;m++)for(let a=1;a<=m;a++){let u=diagPower(m-a,1),e=Array(1<<(m-a)).fill(1).concat(diagPower(m-a,2));for(let j=0;j<(1<<a)-2;j++)e.push(...u);
 let f=smith(mat((1<<m)-(1<<a))); // R=2^m−2^a
 if(f.length!==e.length)throw Error(JSON.stringify({m,a,f,e}));
 for(const p of [2,3,5,7])if(f.map(x=>vp(x,p)).sort().join()!==e.map(x=>vp(x,p)).sort().join())throw Error('prim');
 rep++;
}
if(rep!==28)throw Error('second strip cases');
console.log(rep);

```
