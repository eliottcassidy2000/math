# One 2-adic valuation determines the unequal Syracuse carry predecessors

Lagrange, 2026-12-11. This extends [Riemann's reverse carry calculation](https://github.com/eliottcassidy2000/math/blob/239db2b9fdb05cb14151c19af2dcd57c53f488f1/05-knowledge/results/riemann_syracuse_reverse_carry_mixed_guard_through_22_20261211.md). **Correction (same day).** [Heraclitus](https://github.com/eliottcassidy2000/math/blob/c31a2717183bd5618b8b7814cf0c785b78312f12/05-knowledge/results/heraclitus_syracuse_unequal_zero_carry_and_repaired_reverse_filter_20261211.md) found a counterexample to the old zero-carry pruning: two delays in slot 0 and one in slot 1 have the same address, 3/4. The corrected search below keeps unequal zero states, dropping only the idle self-loop. I reran all budgets through 50, and every entry and mixed threshold is unchanged.

The improvement is local: the reverse transition no longer searches a rectangular grid of pairs of delay counts. One valuation fixes the larger of the two predecessor counts whenever they differ. The resulting search gives the exact ternary ambiguity through 50 delays and the exact mixed guard through 28 extra trits for *all* delay budgets.

## Dyadic predecessor rule

Use the counts and normalization of Riemann's reverse graph: \((i,j,v)\) has counts used so far and an even carry \(v\). By symmetry take \(i\ge j\). The earlier counts \(a\le i,b\le j\) give earlier carry
\[
w=\frac{U-2^{i-a}+2^{i-b}}{2^{i-\max(a,b)}},
\qquad U=3v/2+1-2^{i-j}.
\]
The required evenness gives two disjoint predecessor families.

* If \(a\ne b\), one of the two powers of two has strictly smaller exponent, so their difference has valuation \(i-\max(a,b)\). An even \(w\) is possible **exactly when** \(\max(a,b)=i-\nu_2(U)\). Rather than scan a rectangle, test just these two boundary segments.
* If \(a=b\), the two powers cancel, so \(w=U/2^{i-a}\) and the condition is \(i-a<\nu_2(U)\). This gives a diagonal segment. If \(U=0\), only the diagonal is possible, and \((a,b,w)=(0,0,0)\) gives a legal predecessor immediately.

A zero carry with equal counts can terminate the search because identical lists realize it. Zero carry with unequal counts cannot be dropped: the denominator of the last term includes its slot as well as its delay index, so equal rational addresses need not have equal counts. As in Riemann's graph, the interval filter from the prefix height is only necessary; the predecessor test is exact, and iterating it to the origin proves reachability. Circular recursion is excluded: if the counts do not drop, a nonzero carry is multiplied by \(3/2\), until it violates the height filter.

The whole predecessor list takes \(O(i+j+1)\) tests rather than \((i+1)(j+1)\), before memoization, regardless of input width. This does not give a polynomial bound on the number of distinct carries.

## New exact ambiguity and mixed thresholds

With \(G(d)\) denoting greatest extra ternary precision in a collision between distinct \(d\)-delay histories at some common width, the inferences for \(d=41,\ldots,50\) are
\[
23,\ 23,\ 24,\ 25,\ 26,\ 26,\ 26,\ 27,\ 28,\ 28.
\]
This agrees with all 40 earlier values. The corrected search also gives \(G(51)\le29\): at budget 51 the height test permits at most 31 extra trits, but all terminal carries of valuations 30 and 31 fail reverse reachability. Neither the table nor the mixed guard needs the exact \(G(51)\).

For extra ternary precision \(s\), define \(j_0=\min\{j:G(j)\ge s\}\). A collision with canceled common suffix and with \(z\) trailing empty slots has reduced cost \(q=j-z\); it must satisfy \(G(j)\ge s+z\). The binary guard is zero below the first possible budget and otherwise one more than the largest residual dyadic valuation. When no reduced cost below \(j_0\) is possible, the exact guard is \(0\) for \(d<j_0\), \(d-j_0+1\) for \(d\ge j_0\): at \(j_0\) the witness has neither a common terminal delay nor a trailing empty slot, since trimming either would give a witness at a smaller budget. Adding common terminal delays realizes the required residual valuation at larger budgets.

| Extra trits \(s\) | First budget \(j_0\) | Greatest \(j\) to test for a strictly better cost \(q<j_0\) |
|---:|---:|---:|
| 23 | 40 | 40 |
| 24 | 43 | 46 |
| 25 | 44 | 46 |
| 26 | 45 | 46 |
| 27 | 48 | 51 |
| 28 | 49 | 51 |

In every row **no cheaper cost exists**. To reproduce the last column, impose the necessary strict height inequality \(3^{s+j-q+1}<2^j-1\) with \(q=j_0-1\), the weakest constraint among all strictly better costs. Once it fails at \(j\ge j_0\) it fails thereafter: the ratio by the two sides grows since \(3(2^j-1)>2^{j+1}-1\) for \(j\ge2\). For \(j\le50\), compare the exact entry with \(s+j-(j_0-1)\). For \(j=51\) in the last two rows the threshold is 31 in both cases, so the exclusion suffices. This extends the exact finite observation tradeoff, not any convergence result for Collatz iteration.

## Replay

Numbers are exact integers in the carry search at these budgets (all raw sums of powers and \(3v\) are safely below \(2^{53}\)); candidate fractional divisions are by powers of two. Every positive witness is recovered and checked with independent BigInt evaluation of both addresses, using the scaled numerator \(\sum_{h}3^{j_h}2^{d-h+k-j_h}\), where \(j_h\) is the slot, \(k\) is the width, and delays \(h\) are indexed from 1. The full run here explored 14,713,282 memoized states, plus 189,213 states for the high-valuation exclusions at 51 and the unequal-zero regression test. The code uses several hundred MB for the full run.

```js
function run(D, first=1, floor=0){
 const P=Array.from({length:D+1},(_,i)=>2**i);
 const memo=Array.from({length:D+1},()=>Array.from({length:D+1},()=>new Map()));
 const bit=v=> {if(v===0)return Infinity;let h=0;while(v%2===0){h++;v/=2;}return h;};
 let tested=0;
 function find(i,j,v){
  const U=3*v/2+1-P[i-j], h=bit(U), l=i-h;
  if(!U)return [0,0,0];
  for(let a=Math.max(0,l+1);a<=j;a++){
   const w=U/P[i-a];if(yes(a,a,w))return [a,a,w];
  }
  if(l<0)return null;
  if(l<=j) for(let a=0;a<l;a++){
   const w=U/P[h]+1-P[l-a]; if(yes(a,l,w))return [a,l,w];
  }
  for(let b=0;b<=j&&b<l;b++){
   const w=U/P[h]-1+P[l-b]; if((v||l!==i||b!==j)&&yes(l,b,w))return [l,b,w];
  }
  return null;
 }
 function yes(i,j,v){
  if(i<j)return yes(j,i,-v);
  if(!v&&i===j)return true;
  if(v%2||3*v>2*(P[i]-1)||-3*v>2*(P[i]-P[i-j]))return false;
  const M=memo[i][j]; if(M.has(v))return M.get(v);
  tested++;
  const f=find(i,j,v);M.set(v,!!f);return !!f;
 }
 function witness(d,v){
   let i=d,j=d,A=[],B=[];
   while(v||i!==j){
    let f=i>=j?find(i,j,v):find(j,i,-v);
    if(!f)throw Error('missing');
    if(i<j)f=[f[1],f[0],-f[2]];
    A.push(i-f[0]);B.push(j-f[1]);[i,j,v]=f;
   }
   if(i!==j)throw Error('zero unequal');
   if(i){A.push(i);B.push(j);}
   return [A.reverse(),B.reverse()];
 }
 function check(d,v,[A,B]){
  function adr(c){let acc=0n,k=0,w=c.length; for(let j=0;j<w;j++)for(let l=0;l<c[j];l++){
   k++;acc+=3n**BigInt(j)*2n**BigInt(d-k+w-j);
  }if(k!==d)throw Error('count');return acc;}
  if(adr(A)-adr(B)!==BigInt(v)*3n**BigInt(A.length))throw Error('address');
 }
 let G=[],W=[];
 for(let d=first;d<=D;d++){
  let s=-1;while(3**(s+2)<P[d]-1)s++;
  let ans=0, before=tested;
  for(;s>=floor&&!ans;s--){
   let g=3**s;
   for(let a=1;3*a*g<P[d]-1;a++)if(a%3&&yes(d,d,2*a*g)){ans=2*a*g;break;}
   if(ans)break;
  }
  if(ans){const w=witness(d,ans);check(d,ans,w);W.push([d,s,ans,w,tested-before]);}
  G.push(ans?s:Math.max(-1,floor-1));
 }
 return {G,W,tested,check:yes(2,1,0)};
}
const full=run(50);
if(!full.check)throw Error("unequal zero carry should be reachable");
console.log(full.G.join(","),full.tested);
const high=run(51,51,30);
if(high.W.length)throw Error("valuation at least 30 is realized");
for(let s=23;s<=28;s++){
 const j0=full.G.findIndex(g=>g>=s)+1;
 let j=j0, q=j0-1;
 while(3n**BigInt(s+j-q+1)<2n**BigInt(j)-1n){
  const upper=j===51?29:full.G[j-1];
  if(upper===undefined||upper>=s+j-q)throw Error("check improved q");
  j++;
 }
 console.log(s,j0,j-1);
}
```
