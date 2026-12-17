# The four-coset arithmetic tensor loses different digits at different cuts

The [exact four-cell seam signatures](https://github.com/eliottcassidy2000/math/blob/60d44134e4eadbbb34c8eaf41988ba412e5c284e/research/lonely-runner-four-coset-tensor-seam-recursion.md) give information-theoretic costs for transmitting one exact completion signature. This note gives a different invariant: the integral Smith profiles of the full four-cell table. Each cell uses one of the ten unordered gain pairs mod 4. Let C be the table of labeled lift counts, divided by 16 (an exact division in every entry), and D its Boolean decision table. Order cells as (00,01,10,11), and retain those same marks at both cuts.

| Cut | Normalized count Smith factors (nonzero) | Decision Smith factors (nonzero) |
|---|---|---|
| (00,01,10) vs 11 | six 1s, 4, 4 | six 1s |
| (00,01) vs (10,11) | eight 1s, 2, 2 | eight 1s |

Thus at either cut the normalized count table has **two extra rational modes** relative to the decision table. Reduction mod 2 hides both modes. But the first cut hides them even mod 4: its last two Smith coordinates only become nonzero mod 8. At the balanced cut they are already visible mod 4. This is a filtration statement about the integral row/column spaces, not a claim that changing cut changes the bit count of the earlier finite-message game. It also does not say that each physical entry becomes easier to measure; the Smith maps use integer combinations on either side.

## Standalone replay

Enumerate injective source and arrival slots without a rank assumption. For the invariant factors use only unimodular integer row and column additions and swaps. Euclidean elimination forces each pivot to divide its row and column, then tests divisibility of the remaining block; if it fails, add the offending row to the pivot row and repeat. Every such repair strictly lowers the positive pivot after another Euclidean pass. At the end the successive pivots divide one another.

```js
const P=[];for(let a=0;a<4;a++)for(let b=a;b<4;b++)P.push([a,b]);
function count(a){
 const w=Array(4).fill(0);
 function dfs(i){
  if(i===8)return 1;
  const j=i>>1,l=j>>1,r=2+(j&1);let z=0;
  for(let x=0;x<4;x++){
   const s=1<<x,t=1<<((x+a[i])%4);
   if((w[l]&s)||(w[r]&t))continue;
   w[l]^=s;w[r]^=t;z+=dfs(i+1);w[l]^=s;w[r]^=t;
  }
  return z;
 }
 return dfs(0);
}
const snf=function snf(A){A=A.map(r=>r.map(BigInt));let n=A.length,m=A[0].length,k=0;while(k<Math.min(n,m)){let cand=null;for(let i=k;i<n&&!cand;i++)for(let j=k;j<m;j++)if(A[i][j]!==0n){cand=[i,j];break}if(!cand)break;[A[k],A[cand[0]]]=[A[cand[0]],A[k]];for(const r of A)[r[k],r[cand[1]]]=[r[cand[1]],r[k]];
 for(;;){let swapped=false;for(let i=k+1;i<n;i++)if(A[i][k]){let t=A[i][k]/A[k][k];for(let j=k;j<m;j++)A[i][j]-=t*A[k][j];if(A[i][k]){[A[i],A[k]]=[A[k],A[i]];swapped=true;break;}}
 if(swapped)continue;for(let j=k+1;j<m;j++)if(A[k][j]){let t=A[k][j]/A[k][k];for(let i=k;i<n;i++)A[i][j]-=t*A[i][k];if(A[k][j]){for(const r of A)[r[j],r[k]]=[r[k],r[j]];swapped=true;break;}}
 if(swapped)continue;let z=-1;for(let i=k+1;i<n&&z===-1;i++)for(let j=k+1;j<m;j++)if(A[i][j]%A[k][k]){z=i;break;}if(z<0)break;for(let j=k;j<m;j++)A[k][j]+=A[z][j];
 }
 k++;
}return A.slice(0,k).map((r,i)=>String(r[i]<0n?-r[i]:r[i]));};
const V=P.map(a=>P.map(b=>P.map(c=>P.map(d=>count([...a,...b,...c,...d])/16))));
const count31=V.flat(2), count22=V.flat(1).map(x=>x.flat()), decide=x=>x.map(r=>r.map(y=>+!!y));
const actual=[snf(count31),snf(decide(count31)),snf(count22),snf(decide(count22))];
const want=[["1","1","1","1","1","1","4","4"],["1","1","1","1","1","1"],
 ["1","1","1","1","1","1","1","1","2","2"],["1","1","1","1","1","1","1","1"]];
if(JSON.stringify(actual)!==JSON.stringify(want))throw Error(JSON.stringify(actual));

```

The comparison with [Arithmetic tensor geometry](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex) is now an explicit finite divisible-error phenomenon: two flattenings of the same marked table lose different 2-adic precision. The [marked Smith lattice](https://github.com/eliottcassidy2000/math/commit/c32339b42f1c827212b5e5b6be84154a300d83fd) suggests storing the two nonunit factors instead of recording just complex rank or mod-two rank. The earlier [Kleene/CRT verifier](https://github.com/eliottcassidy2000/math/blob/749ba8bca82e33e0cb41830e0e8e7c3c8ae263cd/research/lonely-runner-kleene-crt-tensor-certificate-and-rank-obstruction.md) can retain those marks in a recursive certificate, but neither this calculation nor the recursion theorem bounds unbounded gate depth.
