# Exact joint exit heights and first mergers without inverse branching

[The single-exit jump table](./gilbreath-forward-exit-exact-multiplicity-jump-table.md) pushes weighted uncertainty through an ordered list of actual panel drivers. It cannot tell whether two heights driven by the **same** panel still represent distinct possibilities, or whether both exceed a cap together. This extends it to one jointly marked pair, with complexity independent of the input-height range for bounded pair separation. No independence approximation or prime-gap conjecture is used.

For nonnegative integer heights \(x,y\) put \(d=y-x\). Let a finite incoming joint weight \(f_d(x)\) be stored by its integer jumps for each \(d\in[-D,D]\). The two coordinates are always subjected to the same ordered drivers \(a\ge0\) through \(x\mapsto|x-a|\). The paired difference magnitude cannot grow, by the reverse triangle inequality. Its parity cannot change.

## Exact update with a height-free storage bound

For \(a\) and \(d\), set \(u=a-\max(0,d)\), \(w=a-\min(0,d)\). Split the \(x\)-axis into the three regions:
- \(x\le u\): both at or below the driver. Reflect and translate \(x'=a-x\), and send the mass to lane \(-d\).
- \(x\ge w\): both at or above it. Translate \(x'=x-a\), and leave the lane \(d\) unchanged. When \(u=w\), assign their common endpoint only to the first region.
- \(u<x<w\): the drivers land between the two heights. There are at most \(|d|-1\) integer positions; send each weight to its exact pair \((|x-a|,\ |x+d-a|-|x-a|)\).

The two truncations can add at most four endpoints per lane to its weighted jump description. Reflection and translation preserve the number of jump locations. An interior point scattered to another lane contributes at most two jumps; collisions of jumps add rather than increasing the bound. Thus from \(b\) input jumps, after \(t\) folds there are at most
\[
b+t\big(4(2D+1)+2D(D-1)\big)
\]
total jump locations. Integrate a lane's table over any intervals for either or both coordinates, or to calculate a joint survival predicate. No part of the bound enumerates the number of inverse histories.

## The first-merger mark

Distinct heights can first merge only at the unique midpoint hit in their current lane: an even \(d\ne0\) and \(x=a-d/2\). Its input mass is the weight of first mergers at that fold, because once the lane is zero it stays zero. Odd differences never merge. Adjacent heights stay adjacent through every integer driver, even when both climb back above a cap. A difference of two persists until one symmetric midpoint hit, which erases it exactly. Thus conjugate folds can erase a contrast without erasing its residue, and an ordered pair records exactly where that happens.

For the [actual late-rebound panel](./gilbreath_actual_prime_exit_last_winner_rebound_20261215.md) with drivers \((3,6,3,3,3,57)\), the actual input was 4. Pair it with the *hypothetical same-panel input* 2 and they merge on the very first driver, finishing together at 55. Pair 4 with a hypothetical 5 instead and the two never merge, finishing at 55 and 56. The hypothetical heights are controls on the exact same driver list, not claims of additional consecutive-prime panels.

## Integer replay

The implementation below stores arbitrary nonnegative interval weights. It was compared with brute-force paired output multiplicities and first-merger counts in 400 small bounded-separation cases. Inputs are tuples [difference, first coordinate low, first coordinate high, multiplicity].

```js
function alg(inits,ds,D){let S=new Map();const put=(m,k,x,w)=>{if(!w)return;if(!m.has(k))m.set(k,new Map());let z=m.get(k),v=(z.get(x)||0)+w;if(v)z.set(x,v);else z.delete(x);};const add=(m,k,l,r,w)=>{if(l<=r){put(m,k,l,w);put(m,k,r+1,-w);}};for(const [k,l,r,w] of inits)add(S,k,l,r,w);const first=[];let b=[...S.values()].reduce((s,z)=>s+z.size,0);for(const a of ds){let T=new Map(),mer=0;for(const [d,z] of S){let v=0,L=0;const u=a-Math.max(0,d),h=a-Math.min(0,d);for(const [x,w] of [...z].sort((a,b)=>a[0]-b[0])){const R=x-1;if(v&&L<=R){let j=Math.min(R,u);if(L<=j)add(T,-d,a-j,a-L,v);let i=Math.max(L,h+(h===u?1:0));if(i<=R)add(T,d,i-a,R-a,v);for(let z=Math.max(L,u+1);z<=Math.min(R,h-1);z++){let X=Math.abs(z-a),Y=Math.abs(z+d-a);add(T,Y-X,X,X,v);if(d&&X===Y)mer+=v;}}v+=w;L=x;}}S=T;first.push(mer);b+=4*(2*D+1)+2*D*(D-1);if([...S.values()].reduce((s,z)=>s+z.size,0)>b)throw Error("bound");}return [S,first];}
```

A proof of an actual prime wall still has to supply the incoming correlated uncertainty set; this theorem shows what can be propagated once it is available.
