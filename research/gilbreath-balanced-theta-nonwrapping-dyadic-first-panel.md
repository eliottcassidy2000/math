# A literally balanced dyadic theta on every power-of-two tape

The [unrestricted bicyclic benchmark](https://github.com/eliottcassidy2000/math/blob/015928cabe1cf7fa4efcdea79cd44cea2250d588/research/gilbreath-two-audit-unrestricted-balanced-theta-optimum.md) asks whether a balanced theta can be realized by actual nonwrapping dyadic comparisons. Yes: for every N=2^m≥4 there is such a panel of N+1 distinct cells whose three series classes all have length floor((N+1)/3) or ceil((N+1)/3). This reaches the unrestricted optimal size of the worst suspect class; it does **not** imply the unrestricted parallel repair length with the physical chords.

For N=4 take branches (1,2), (1,3,2), (1,0,2). For N=8 take the three routes on the binary 3-cube:
```
0–1–3–7,  0–2–6–7,  0–4–5–7.
```
For N≥16 write N=12k+d, where d=4 or 8 (the two residues of positive powers of two after 2). Use a two-position left cap, starting the three paths as (1), (1), (1,0). In each of the k consecutive 12-position tiles at positions 2+12j,…,13+12j, traverse these three same-lane lists in increasing order:
```
A: (0,1,2,4),   B: (3,5,7,11),   C: (6,8,9,10).
```
The wrap to the next tile stays on its lane; the gaps are powers of two within each list and at each wrap. Attach the paths to the right cap by using one of these lists, in *reverse* order and reflected by x↦N−1−x:
```
d=4:  (1),     (1,0),   (1)
d=8:  (2,1,5), (2,0,4), (2,3)
```
For d=4 the left-entry links into the repeating middle have strides 1,4,8, and the right links out have strides 8,2,2; for d=8 the corresponding right strides are 8,2,4. The caps themselves use only dyadic gaps. Their vertices are disjoint except at the common root. Thus these paths cover every vertex exactly once except the shared endpoints. The lengths are (4k+1,4k+2,4k+2) or (4k+3,4k+3,4k+3), summing to N+1. No aligned-hypercube assumption is made.

After a bad syndrome the suspect series class is exactly one branch. Every internal vertex on that branch admits a dyadic comparison to a vertex on a different branch, at distance at most four when N≥8. Inside the periodic region far from a cap this follows from the six distinct residues at offsets ±1,±2,±4, of which at most four can be on a single lane. In the cap boundary bands it is the same finite check at each end: the N=16 and N=32 cases cover the two cap types, and all later tiles just translate the residue pattern. Other-branch signs relative to the common endpoints are already known (there is no error on them), so such a comparison reads whether the erroneous edge comes before or after the chosen vertex on the suspect branch. Hence adaptive repair achieves the exact information bound ceil(log₂(maximum branch length)) with *no rereads* for N≥8. For N=4 a repeat after the lie is spent suffices. Optimal parallel repair using only physical chords requires further work.

```js
function T(N){if(N===4)return [[1,2],[1,3,2],[1,0,2]];if(N===8)return [[0,1,3,7],[0,2,6,7],[0,4,5,7]];const p=[[0,1,2,4],[3,5,7,11],[6,8,9,10]],left=[[1],[1],[1,0]],rc=N%12===4?[[1],[1,0],[1]]:[[2,1,5],[2,0,4],[2,3]],k=(N-(N%12))/12;
return p.map((a,i)=>[...left[i],...Array.from({length:k},(_,j)=>a.map(x=>2+12*j+x)).flat(),...[...rc[i]].reverse().map(x=>N-1-x)]);}
const isD=x=>x>0&&!(x&(x-1));
function inspect(N){const a=T(N),s=a[0][0],t=a[0].at(-1),seen=new Set([s,t]);let bad=[];for(const z of a){if(z[0]!==s||z.at(-1)!==t||z.some((x,i)=>i&&!isD(Math.abs(x-z[i-1]))))throw Error(N+"bad edge");const M=new Set(z);for(const x of z.slice(1,-1)){if(seen.has(x)||x<0||x>=N)throw Error(N+"bad vertex");seen.add(x);if(![1,2,4,-1,-2,-4].some(d=>x+d>=0&&x+d<N&&!M.has(x+d)))bad.push(x);}}if(seen.size!==N||Math.max(...a.map(z=>z.length-1))!==Math.ceil((N+1)/3))throw Error("not balanced "+N);return [N,a.map(x=>x.length-1),bad];}

console.log(Array.from({length:11},(_,j)=>inspect(2**(j+2))));
```
