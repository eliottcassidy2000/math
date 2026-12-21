# A fast terminal-bank compiler and strong coverage through r=15

[Euler's exact bank](https://github.com/eliottcassidy2000/math/blob/22143bfecf1dba8678a3f08613dc21bc07572416/research/euler-chan-pak-five-terminal-bank-closes-small-gap.md) gives full endpoint-gap coverage through r=10. The same five-terminal bank misses **one** target at r=11, misses **none** at r=12,13,14, and misses **two** at r=15. An explicit six-terminal witness repairs each of the three misses, giving complete finite coverage through r=15. This does not assert eventual coverage or a bound on the feedback vertex number of each bank member.

## Exact split: what crosses the seam

For a binary word of value B, the inversion score Q obeys Q(2t)=Q(t)+ceil(t/2) and Q(2t+1)=Q(t). The bank signature (h,g,C,D) reads g+2hQ(B)+CB+D(B mod 2), by [Hadamard's exact gluing law](https://github.com/eliottcassidy2000/math/blob/d8dce1e6ec9265d0e88d073e49526515b6b8dd52/research/hadamard-chan-pak-terminal-bank-four-invariants.md).

Write B=2^k x+y, with 0≤y<2^k. For the k padded suffix bits, let b indicate that the first bit is zero, and let W be the sum of 2^(i−1) over zero bits at later offsets i=1,...,k−1, from the left. Then
```
Q(B) = Q(x)+Q(y)+W x+b ceil(x/2).
```
Indeed an appended zero at positive offset i adds ceil((2^i x+suffix_prefix)/2), and only offset zero requires retaining the prefix parity. This is the exact carry across the cut.

Let X=2^(n−k), where n is word width, and choose k with C·2^k≥2hX. The score is strictly increasing in x. To see it, Q(t+1)−Q(t)≥−t/2: for even t=2u the difference is −ceil(u/2), and for odd t=2u+1 it is Q(u+1)−Q(u)+ceil((u+1)/2)≥0 by induction. Thus each x increment costs at least C·2^k/2. For each y binary-search the first x in the gap then enumerate its consecutive in-gap hits. At fixed terminal signature there are O(1) widths to test, since B has leading 1 and the upper and lower bounds in Euler's replay differ by a constant ratio in 2^n. Balanced k gives 2^k,X=O(N), and the number of hits per y is bounded independently of N. Hence the bank scan takes O(N log N) per fixed signature instead of O(N²); arithmetic operation count with exact integer scores.

## Census

| r | gap size | through triangle | through size four | through size five | missed after size five |
|---:|---:|---:|---:|---:|---|
| 8 | 191 | 133 | 184 | 191 | none |
| 9 | 383 | 277 | 373 | 383 | none |
| 10 | 767 | 514 | 740 | 767 | none |
| 11 | 1535 | 1086 | 1472 | 1534 | 8394997 |
| 12 | 3071 | 2147 | 2947 | 3071 | none |
| 13 | 6143 | 4262 | 5891 | 6143 | none |
| 14 | 12287 | 8648 | 11831 | 12287 | none |
| 15 | 24575 | 17070 | 23674 | 24573 | 2147588071, 2147630887 |

Each column includes the one-apex bank. The six-terminal witnesses are below. Terminal codes and I use Euler's edge/mark convention. The back-reachability test holds for all: every terminal vertex reaches I, and the chain begins with 1, so these repairs are strong.

| H | terminal code | I mask | word | (h,g,C,D) |
|---:|---:|---:|---|---|
| 8394997 | 22402 | 4 | 100100110011110101 | (37,77,44,4) |
| 2147588071 | 16296 | 56 | 1111101111101001110001010 | (3,43,63,1) |
| 2147630887 | 17050 | 2 | 1011011001000000100100110 | (41,101,65,5) |

## Replay
Define b4=bank(4) and b5=bank(5) with the pinned Euler bank generator. Then:
```js
function scan(r){const N=2**r,L=2*N*N+3*N+1,U=2*N*N+9*N/2+1,M=N/2;let seen=new Uint8Array((U-L)/2-1),R=[0],J=[0];for(let x=1;x<M;x++){const u=x>>1;R[x]=R[u]/2+(x&1)*M/2;J[x]=J[u]+(x&1)*Math.ceil(u/2)}for(let y=0,a=[0,0];y<M;y++)for(let z=0;z<2;z++){let f=x=>1+2*(N*N+N*(x-y)-R[x]+R[y]-x*y-J[x]-J[y]-z*(Math.ceil(x/2)+Math.ceil(y/2)));while(a[z]<M&&f(a[z])<=L)a[z]++;for(let x=a[z];x<M&&f(x)<U;x++)seen[(f(x)-L)/2-1]=1}
let counts=[seen.reduce((s,x)=>s+!!x,0)], bankCounts=[],tried=0,maxwidth=0;const B=[[3,5,3,1],[3,5,6,2],...b4,...b5]; const qa=[0];for(let x=1;x<2*N;x++)qa[x]=qa[x>>1]+(x&1?0:Math.ceil((x>>1)/2));const wit={};
for(let ii=0;ii<B.length;ii++){let [h,g,C,D,m,I]=B[ii];for(let n=1;;n++){if(g+C*2**(n-1)+Math.min(0,D)>=U)break;if(g+(h+C)*2**n+Math.max(0,D)<=L)continue;let k=Math.max(1,Math.ceil((n+Math.log2(h/C)+1)/2)),A=2**k, Y=A, X=2**(n-k);if(X<2){for(let x=2**(n-1);x<2**n;x++){let z=g+2*h*qa[x]+C*x+D*(x%2);if(z>L&&z<U)seen[(z-L)/2-1]=1}continue;} if(Y>qa.length||X>qa.length||C*A<2*h*X)throw Error("bound");
for(let y=0;y<Y;y++){let v=y,b=(y<A/2?1:0),q=qa[y],W=0;for(let t=0;t<k-1;t++,v>>=1)if((v&1)===0)W+=2**(k-2-t);let S=g+2*h*q+C*y+D*(y&1), T=C*A+2*h*W;let f=x=>S+T*x+2*h*(qa[x]+b*Math.ceil(x/2));if(f(X-1)<=L||f(X/2)>=U)continue;let lo=X/2,hi=X;while(lo<hi){let p=(lo+hi)>>1;if(f(p)<=L)lo=p+1;else hi=p}for(let x=lo;x<X;x++){let a=f(x);if(a>=U)break;let id=(a-L)/2-1;if(!Number.isInteger(id))throw Error("parity");if(!seen[id]&&ii>=24){wit[a]={h,g,C,D,m,I,bits:(x*A+y).toString(2)};}seen[id]=1;tried++;} } maxwidth=Math.max(maxwidth,n)}
if(ii===1||ii===23||ii===223)counts.push(seen.reduce((s,x)=>s+!!x,0));}
return {r,L,U,gap:seen.length,counts,tried,maxwidth,missed:[...seen.entries()].filter(([,x])=>!x).map(([j])=>L+2*(j+1)),sampleNew:Object.entries(wit).slice(0,2)}}
for(let r=8;r<=15;r++)console.log(scan(r));
```
For any of the three six-terminal records, separately reconstruct the terminal by its code, use the reachability and signature routines in the same pinned generator with exactly that code and mark, and evaluate Q by its two append recurrences. This is a finite certificate; no six-terminal completeness claim is made.
