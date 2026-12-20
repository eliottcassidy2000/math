# Sharp first-live deadlines for balanced one-shared-variable cubic plateaus

Combine [Gauss's slice-rank triangle](https://github.com/eliottcassidy2000/math/blob/2483e8f31141fcb72844e77ba423d9f15f53d168/research/gauss-gilbreath-shared-variable-cubic-plateau-rank-triangle.md) with [the quadratic first-live theorem](https://github.com/eliottcassidy2000/math/blob/7d5cf81ea16605c60948a5f205b5eb1a56d4bb20/research/gauss-gilbreath-quadratic-plateau-first-live-rank-budget.md). Let F(x,y)=Q(x,y)+xP(y), with x the **highest numerical address bit**, n lower bits y, W=2^n, and P homogeneous quadratic of alternating rank 2s>0. Assume F balanced. All first-live indices are zero-based.

The sharp deadline using only n and s is

    rank-deficient 2s<n:
      3W/4 if s=1,2;  W/2 if s≥3;
    full rank 2s=n, n≥4:
      3W/4 if s=2;    3W/8 if s≥3.

For n=2, s=1 no balanced F exists. Sharpness is over all P of that rank and over Q; a fixed P in a fixed set of coordinates can impose an earlier deadline.

## Two exclusive mechanisms

The first slice cannot be zero or one everywhere: global balance would force the opposite constant in the second slice, contradicting 2s>0. Thus the first live bit is in the first W sites. The two slice weights must add to W, and there are two cases.

1. **Neither slice is balanced.** Equal opposite biases require equal polar half-ranks r=t. The triangle forces r≥ceil(s/2). The quadratic deadline therefore gives 3·2^(n−ceil(s/2)−1). To attain it, realize the slice ranks r,r with a difference of rank 2s by the rank triangle, except for the excluded n=2 chart. Simultaneous congruence places the first matrix in the coordinate form of the late quadratic extremizer. Choose the first slice to be that extremizer, then choose the affine part and constant of the second to have opposite bias. These choices are independent in the cubic presentation.

2. **Both slices are balanced.** If 2s<n take first slice affine of rank zero and second slice of half-rank s. Both can be balanced; the first lights as late as W/2. No positive-rank balanced quadratic can beat this, by the quadratic bound. If 2s=n, neither slice can have half-rank s because a nonsingular quadratic is not balanced. The triangle then forces both half-ranks ≥1; taking ranks 1 and s−1 achieves the quadratic balanced deadline 3W/8. As above, choose the extremal first slice by simultaneous congruence and then independently choose a balanced affine term for the second, which has a radical. This case is empty for n=2.

Taking the maximum of the two mechanisms proves all displayed values. Without the balance screen the first slice may be identically zero; the sharp rank-only deadline becomes W+3·2^(n−s−1), attained by putting a rank-s quadratic extremizer in the second slice alone.

This transfers three different constraints: the rank triangle couples both directions, the quadratic deadline reads the first live address rather than the total count, and the plateau balance screen distinguishes the late unbalanced pair from the two balanced slices. It assumes an already certified binary register and x in the actual high-bit position, not a free reordering of the physical scan.

## Exhaustive replay through five lower bits

```js
console.log((()=>{const out=[];for(let n=2;n<=5;n++){const N=2**n,E=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push([1<<i,1<<j]);const M=1<<E.length, rank=[], wt=[],X=[];for(let a=0;a<M;a++){let R=new Uint16Array(n),g=new Uint8Array(N);for(let j=0;j<E.length;j++)if(a>>j&1){let [u,v]=E[j];R[Math.log2(u)]|=v;R[Math.log2(v)]|=u;for(let y=0;y<N;y++)g[y]^=Number((y&(u|v))===(u|v))}let r=0;for(let j=0;j<n;j++){let i=r;while(i<n&&!(R[i]>>j&1))i++;if(i===n)continue;[R[i],R[r]]=[R[r],R[i]];for(let h=r+1;h<n;h++)if(R[h]>>j&1)R[h]^=R[r];r++}rank[a]=r/2;let W=new Map();for(let l=0;l<N;l++)for(let c=0;c<2;c++){let z=0,f=N;for(let y=0;y<N;y++){let b=c^g[y],p=l&y;while(p){p&=p-1;b^=1}if(b){z++;f=Math.min(f,y)}}W.set(z,Math.max(W.get(z)??-1,f))}wt[a]=W;}let ans=Array(n/2|0).fill(-1);for(let a=0;a<M;a++)for(let b=0;b<M;b++)if(rank[b])for(let [z,f] of wt[a])if(wt[a^b].has(N-z)){let first=z?f:N+wt[a^b].get(N);ans[rank[b]-1]=Math.max(ans[rank[b]-1],first)}
for(let s=1;s<=n/2;s++){let r=Math.ceil(s/2),u=n===2?-1:3*2**(n-r-1),v=2*s<n?N/2:n===2?-1:3*N/8;if(ans[s-1]!==Math.max(u,v))throw Error([n,s,ans]);}out.push([n,ans]);}return out})());
```
