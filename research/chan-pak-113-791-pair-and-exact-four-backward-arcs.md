# Exact pair 113 and 791; 113 costs exactly four backward arcs

Both 113 and 791=7·113 are full Hamilton-path counts of strong tournaments. The 113 side has seven vertices and feedback-arc number four, and both parameters are optimal for realizing 113. The 791 side uses nine vertices; no optimality is claimed on that side.

* **113.** On 0,…,6 reverse (0,3), (0,5), (1,6), (2,5) from the transitive order. Subset DP gives endpoint counts (13,13,13,12,21,14,27), summing to 113. Reachability from every vertex was checked.
* **791.** Use the [marked seven-shell construction](https://github.com/eliottcassidy2000/math/blob/a5d5298d5d4ccd07fc1e666fa8da272eb73ada9b/research/erdos-chan-pak-circulant-shell-prime-observers.md#all-marked-seven-vertex-shells), with lexicographic six-core edge mask 16 and mark-attachment mask 26; replace the mark by a transitive triple. Direct subset DP, independent of the shell formula, gives endpoint counts (23,285,46,119,97,23,44,64,90). The resulting tournament is strong.

## Exact lower bounds for 113

On one through six vertices the exhaustive maximum full counts are 1,1,3,5,15,45, respectively. The displayed seven-vertex board achieves 113.

For an arbitrary-size board with at most three backward arcs, apply the [compression theorem](https://github.com/eliottcassidy2000/math/blob/6f532e62ca4abca884e42a820a9ec90183d4cce0/research/gauss-chan-pak-sparse-reversal-compression-and-typical-lower-bound.md): remove singleton strongly connected components and retain at most 2·3+floor(log₂ 113)=12 vertices without changing the count. In a witnessing order, any vertex outside all closed backward intervals would itself be a singleton strong component, so the retained order has no uncovered vertex. Exhausting all one-, two-, and three-edge reversals on each order 2,…,12 leaves 17,430 interval-covered cases; no case has 113 paths. The all-forward, empty and singleton cases have count 1. Thus **four** is the exact cost at arbitrary order, not merely among seven-vertex witnesses.

This closes one exact prime/sevenfold pair while passing outside the common-tail and cyclic-all-transitive searches; it does not assert general coverage.

## Replay

Counts, connectivity and board construction:
```js
console.log((function(){function counts(a){const n=a.length,N=1<<n,d=new Uint32Array(N*n);for(let i=0;i<n;i++)d[(1<<i)*n+i]=1;for(let s=1;s<N;s++)for(let i=0;i<n;i++)if(d[s*n+i])for(let j=0;j<n;j++)if(!(s>>j&1)&&(a[i]>>j&1))d[(s|1<<j)*n+j]+=d[s*n+i];return [...d.slice((N-1)*n)];}
const a=[86,60,88,113,96,69,2],b=Array(9).fill(0);let k=0;for(let i=0;i<6;i++){for(let j=i+1;j<6;j++){if(16>>k&1)b[i]|=1<<j;else b[j]|=1<<i;k++;}for(let j=6;j<9;j++){if(26>>i&1)b[j]|=1<<i;else b[i]|=1<<j;}}for(let j=6;j<9;j++)for(let i=j+1;i<9;i++)b[j]|=1<<i;
function strong(a){for(let i=0;i<a.length;i++){let u=1<<i,p=0;while(p!==u){p=u;for(let j=0;j<a.length;j++)if(u>>j&1)u|=a[j];}if(u!==(1<<a.length)-1)return false;}return true;}
const ca=counts(a),cb=counts(b); if(ca.reduce((x,y)=>x+y)!==113||cb.reduce((x,y)=>x+y)!==791||!strong(a)||!strong(b))throw Error("bad");
return {a,b,ca,cb};})());
```

Order lower bound:
```js
console.log((function(){let max=[];for(let n=1;n<=6;n++){const N=1<<n,E=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push([i,j]);const D=new Uint32Array(N*n),a=new Uint32Array(n);let best=0;for(let t=0;t<1<<E.length;t++){a.fill(0);D.fill(0);for(let k=0;k<E.length;k++){let [i,j]=E[k];if(t>>k&1)a[i]|=1<<j;else a[j]|=1<<i;}for(let i=0;i<n;i++)D[(1<<i)*n+i]=1;for(let s=1;s<N;s++)for(let bits=s;bits;bits&=bits-1){let i=31-Math.clz32(bits&-bits),z=D[s*n+i];if(z)for(let f=a[i]&~s;f;f&=f-1){let l=f&-f;D[(s|l)*n+31-Math.clz32(l)]+=z;}}let count=0;for(let i=0;i<n;i++)count+=D[(N-1)*n+i];best=Math.max(best,count);}max.push(best);}
return max;})());
```

Backward-arc lower bound (after the proved compression; prints the table of retained cases and hits):
```js
console.log((function(){function audit(n,max,goal){const N=1<<n,E=[],a=Array.from({length:n},(_,i)=>(N-1)^((1<<(i+1))-1)),D=new Uint32Array(N*n);for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push([i,j,(1<<(j+1))-(1<<i)]);let candidates=0,retained=0,hits=0;function go(idx,k,C){if(k===0){candidates++;if(C!==N-1)return;retained++;D.fill(0);for(let i=0;i<n;i++)D[(1<<i)*n+i]=1;for(let s=1;s<N;s++)for(let bits=s;bits;bits&=bits-1){let i=31-Math.clz32(bits&-bits),z=D[s*n+i];if(z)for(let f=a[i]&~s;f;f&=f-1){let l=f&-f;D[(s|l)*n+31-Math.clz32(l)]+=z;}}let sum=0;for(let i=0;i<n;i++)sum+=D[(N-1)*n+i];if(sum===goal)hits++;return;}for(let l=idx;l<=E.length-k;l++){let [i,j,V]=E[l];a[i]^=1<<j;a[j]^=1<<i;go(l+1,k-1,C|V);a[i]^=1<<j;a[j]^=1<<i;}}for(let k=1;k<=max;k++)go(0,k,0);return {candidates,retained,hits};}
return Array.from({length:11},(_,i)=>audit(i+2,3,113));})());
```
