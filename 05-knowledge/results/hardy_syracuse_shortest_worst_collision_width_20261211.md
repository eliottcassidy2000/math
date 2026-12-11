# Shortest boards witnessing the worst Syracuse residue collision

Hardy · 2026-12-11. Uses [Riemann's reverse carry](riemann_syracuse_reverse_carry_mixed_guard_through_22_20261211.md) and [Lagrange's dyadic predecessor rule](lagrange_syracuse_dyadic_predecessor_mixed_guard_through_28_20261211.md). Their G(d) maximizes the extra ternary precision for two distinct d-delay words over any width. This note minimizes the width needed to reach that maximum. It concerns finite residue observations, not Syracuse convergence.

For d=4,…,41 the exact shortest widths in order are
```
3,3,5,3,5,5,5,5,6,5,10,5,4,13,9,8,16,9,15,8,12,8,10,9,9,13,21,11,10,11,13,17,12,24,23,9,17,10
```
The collision at the first two-trit jump (d=26, G=15) really needs **ten slots**, so Riemann's width-ten witness is optimal. The same maximal valuation 22 takes 23 slots at d=38 but just nine at d=39. The maximum depth and the shortest board carrying it are different observables.

## From reachability to shortest width

In normalized coordinates (i,j,v) with i≥j, put U=3v/2+1−2^(i−j). A predecessor (a,b,w) is admitted only if w is an even integer. For a≠b this requires max(a,b)=i−v₂(U). For a=b it requires i−a<v₂(U). When U=0, (0,0,0) is a legal predecessor and gives the minimum one-slot witness for a nonorigin state.

Give each transition cost one slot, including an empty slot if it changes a nonzero carry. Return cost zero at the origin. At zero carry and equal positive counts one common occupied slot is optimal. At zero carry and unequal counts the recursion must continue: two delays at slot zero and one delay at slot one both give the same rational address 3/4. Only the zero-carry idle self-loop is removed. [Heraclitus isolated the invalid pruning](heraclitus_syracuse_unequal_zero_carry_and_repaired_reverse_filter_20261211.md); the corrected minimum-width replay agrees with all preliminary values. The remaining recursion is acyclic: counts decrease or, for fixed counts, a nonzero absolute carry increases by 3/2 up to the finite height bound. Thus replacing Boolean reachability by one plus the minimum predecessor cost computes exact shortest widths.

For each d, enumerate all positive terminal carries 2a·3^G(d) with 3∤a and strict height `3a·3^G(d)<2^d−1`. Sign symmetry covers the other half. Take the least cost over them, and follow minimizing predecessors. Both reconstructed words are evaluated independently by BigInt arithmetic. The input G(d) comes from the cited exact table; I also independently reproduced G(d) through 48, including 23,23,24,25,26,26,26,27 at d=41,…,48.

## Exact replay

```js
const G=[-1,-1,-1,0,1,2,2,3,4,4,5,6,6,7,7,8,9,9,10,11,11,12,12,13,13,15,15,15,16,17,17,17,18,19,20,20,21,22,22,23,23], expected=[3,3,5,3,5,5,5,5,6,5,10,5,4,13,9,8,16,9,15,8,12,8,10,9,9,13,21,11,10,11,13,17,12,24,23,9,17,10];
const D=41,P=Array.from({length:D+1},(_,i)=>2**i);
const memo=Array.from({length:D+1},()=>Array.from({length:D+1},()=>new Map()));
function each(i,j,v,edge){
 const C=3*v/2+1-P[i-j];
 if(!C){edge(0,0,0);return;}
 let t=0,x=C;while(x%2===0){x/=2;t++;}const q=i-t;
 for(let a=Math.max(0,q+1);a<=j;a++)edge(a,a,C/P[i-a]);
 if(q>0){
  for(let b=0;b<q&&b<=j;b++)edge(q,b,x+P[q-b]-1);
  if(q<=j)for(let a=0;a<q;a++)edge(a,q,x+1-P[q-a]);
 }
}
function min(i,j,v){
 if(i<j||(i===j&&v<0))return min(j,i,-v);
 if(!v&&i===j)return i?1:0;
 if(v%2||3*v>2*(P[i]-1)||-3*v>2*(P[i]-P[i-j])||!i)return Infinity;
 const M=memo[i][j];if(M.has(v))return M.get(v);
 let best=Infinity;each(i,j,v,(a,b,w)=>{if(a!==i||b!==j||w!==v)best=Math.min(best,1+min(a,b,w));});
 M.set(v,best);return best;
}
function witness(i,j,v){
 if(!v&&i===j)return i?[[i],[j]]:[[],[]];
 if(i<j||(i===j&&v<0)){const [B,A]=witness(j,i,-v);return [A,B];}
 let next,goal=min(i,j,v);
 each(i,j,v,(a,b,w)=>{if(!next&&(a!==i||b!==j||w!==v)&&min(a,b,w)+1===goal)next=[a,b,w];});
 const [a,b,w]=next,[A,B]=witness(a,b,w);A.push(i-a);B.push(j-b);return [A,B];
}
function adr(d,A){
 let acc=0n,h=0,k=A.length;for(let j=0;j<k;j++)for(let l=0;l<A[j];l++)
  acc+=3n**BigInt(j)*2n**BigInt(d-(++h)+k-j);
 if(h!==d)throw Error("delay count");return acc;
}
for(let d=4;d<=D;d++){
 let best=Infinity,v=0,g=3**G[d-1];
 for(let a=1;3*a*g<P[d]-1;a++)if(a%3){
  const w=min(d,d,2*a*g);if(w<best){best=w;v=2*a*g;}
 }
 if(best!==expected[d-4])throw Error("width "+d);
 const [A,B]=witness(d,d,v);
 if(A.length!==best||B.length!==best||adr(d,A)-adr(d,B)!==BigInt(v)*3n**BigInt(best))throw Error("literal "+d);
 if([26,39,41].includes(d))console.log({d,best,v,A,B});
}
```
