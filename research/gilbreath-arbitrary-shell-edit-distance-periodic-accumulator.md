# All-phase edit distance for arbitrary named valuation shells

The [shell-forest edit formula](https://github.com/eliottcassidy2000/math/blob/63f302cdf58278e1a62a3788c9c997287d28fb53/research/gilbreath-valuation-shell-exact-raw-edit-distance.md) says to sum the minority counts on the observed equality components. For any shell set J, consecutive or not, the entire endpoint-phase profile can be evaluated in **O(N 2^|J| + Q)** operations and **O(N+Q)** memory, where N is the length of the observed source prefix and Q=2^(1+max J). This is an exact edit-distance computation, not an optimization of a raw read bank across unknown phases.

## Root decomposition

In reversed coordinates y=e−i, the parent clears the lowest set bit when its index belongs to J. A nonzero component root z has lowest set bit t outside J. Its descendants are exactly z+u, where u runs over all submasks of the selected bits strictly below t: to reach z, those bits can simply be cleared in increasing order. Within each Q-block there are also roots z≡0 mod Q with the same rule using all selected bits. This partitions every component into a root type t, with the top type 1+max J representing roots divisible by Q.

Write x=e−z in forward coordinates. For each fixed type t, its component draws observed bits at positions x−u as u runs over the same submasks, retaining only positions in [0,N). Its minority M_t(x) depends on x, not on the endpoint e. It contributes for exactly those phases e≡x+2^t modulo 2^(t+1), or e≡x modulo Q for the top type. Take any representative endpoint e≥N−1; when a component has observed sites its root is within the nonnegative reversed domain automatically. This also retains ragged components at both ends of the observed prefix.

For each type, add M_t(x) into the array of the indicated period, then lift that whole array to the final length Q by repetition. The type-specific periods sum to less than 2Q. To combine them in O(Q), visit the periods in increasing order and double the running array at each scale, adding the array for that scale. There is no phase-by-phase forest scan.

## Work bound and check

If a non-top type has m selected bits below it, its submask list has length 2^m. Avoid scanning empty x: equivalently, for each submask u visit the N values x=i+u and accumulate the two bit counts. To avoid a factor for repeated m across many absent bits, group types with the **same** submask list. Compute their common minority function once. More directly, first form the two count arrays modulo the **largest period** in that group, keeping separate counts for each distinct x; only after taking minorities fold values into that period. Every smaller period in the group is a dyadic divisor, so calculate its bucket array by pairwise adding successive halves, then rotate by the relevant 2^t. Increasing groups have distinct m, hence their total submask work is bounded by N·(1+2+…+2^|J|). The largest possible index x is N+Q−2. Touch and clear only positions x that were updated; the cost of minority extraction stays within the same bound. Dyadic bucket work sums to O(Q) across all types. This proves the stated bound.

A short direct implementation of the formula, prior to these speedups, is below. The reference comparison confirms nonadjacent as well as adjacent shell choices on all binary prefixes of length through ten.

```js
function fast(a,J){const l=a.length,Q=2**(Math.max(...J)+1),S=new Set(J),d=new Int32Array(Q);for(let t=0;t<=Math.max(...J)+1;t++)if(!S.has(t)){const sub=[0];for(const s of J)if(s<t)sub.push(...sub.map(r=>r+2**s));const mod=t===Math.max(...J)+1?Q:2**(t+1),rho=t===Math.max(...J)+1?0:2**t,V=new Int32Array(mod);for(let x=0;x<l+sub.at(-1);x++){let m=0,n=0;for(const u of sub)if(x>=u&&x-u<l){m+=a[x-u];n++;}V[(x+rho)%mod]+=Math.min(m,n-m);}for(let e=0;e<Q;e++)d[e]+=V[e%mod];}return [...d];}
function brute(a,J){
 const Q=2**(Math.max(...J)+1),S=new Set(J.map(j=>2**j));
 return Array.from({length:Q},(_,e)=>{
  const C=new Map();
  for(let i=0;i<a.length;i++){
   let y=e+Q*(a.length+1)-i;
   while(y&&S.has(y&-y))y-=y&-y;
   const v=C.get(y)??[0,0];v[a[i]]++;C.set(y,v);
  }
  return [...C.values()].reduce((s,[x,y])=>s+Math.min(x,y),0);
 });
}
for(let n=1;n<=10;n++)for(let v=0;v<2**n;v++)
 for(const J of [[0,2],[0,1,3],[1,3,4],[0,1,2]]){
  const a=Array.from({length:n},(_,i)=>v>>i&1);
  if(fast(a,J).join()!==brute(a,J).join())throw Error([n,v,J]);
 }
```

The key distinction is that a component needs **one shared minority decision** before folding by phase. Folding observations into a residue class before computing minority would mix unrelated components and overstate the resistance to edits. This is an exact auxiliary parity audit, not a height bound on the actual prime wall.
