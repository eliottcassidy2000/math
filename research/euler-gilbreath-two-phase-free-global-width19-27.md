# Two phases with optimized curvature at widths 19–29

Extend [Shannon's fixed-curvature frontiers through 25](https://github.com/eliottcassidy2000/math/blob/b1a3a8651f588c3709531bd84d29d8e8329dea04/research/shannon-gilbreath-two-mixed-phase-curvature-three-through-width25.md). Minimize drift s first, then curvature c (positive odd and c<s); for a genuine dilation additionally impose c|s. A cut (a,b) sends the first a negative and first b positive seams to one phase, and the rest to another. The optimal examples below all use this order. Both orders are checked in the minimization.

| Width | Free curvature (s,c); cut | Genuine odd dilation (s,c); cut |
|--:|---|---|
| 19 | (1155,609); (8,10) | (15015,165); (8,10) |
| 21 | (1155,951); (9,12) | (19635,255); (9,10) |
| 23 | (4620,2631); (12,11) | (19635,255); (11,12) |
| 25 | (15015,2427); (9,10) | (165165,21); (11,14) |
| 27 | not computed | (285285,195); (16,11) |
| 29 | not computed | (2807805,357); (11,12) |

At width 25 the free optimum already occurs at the compulsory half-width primorial, while the least genuine dilation needs eleven times that drift. Yet even the genuine dilation cuts the drift by a factor of about 69 compared with fixing curvature to three (165,165 versus 11,411,400, ratio about 69.09).

## Replay

The interval property follows because for each site its label is monotone in the seam position (two possible values, with one switch). So a phase compatible with two seams is compatible with all seams between. To cover each sign with two intervals it suffices to test a prefix and suffix, with independent order per sign. The required divisibility by primes through (n+1)/2 is from [separated-phase endpoint rigidity](https://github.com/eliottcassidy2000/math/blob/bc86764cdf48be41554c91acef92e69e09dc9706/research/gauss-gilbreath-separated-phase-active-slope-endpoint-rigidity.md), applying it to s/c if p∤c, and to the complete index interval if p|c. Check both phases through 3(n−1); no prime larger than that can be exhausted by one phase's offsets.

```js
const primes=n=>Array.from({length:n-2},(_,i)=>i+3).filter(p=>{for(let d=2;d*d<=p;d++)if(!(p%d))return false;return true;});
function divisors(s){
 const a=[];for(let i=1;i*i<=s;i++)if(s%i===0){
 if(i%2&&i<s)a.push(i);const j=s/i;if(j!==i&&j%2&&j<s)a.push(j);
 }return a.sort((a,b)=>a-b);
}
const scan=function scan(n,limit,onlyDiv=false){const P=primes(3*(n-1));const B=Array.from({length:2},(_,e)=>Array.from({length:n-1},(_,j)=>Array.from({length:n},(_,i)=> (i-+(i>j))%2*(e?1:-1))));const base=P.filter(p=>p<=(n+1)/2).reduce((a,b)=>a*b,1);
const W=P.map(p=>Array.from({length:p},(_,s)=>Array.from({length:p},(_,c)=>B.map(b=>b.map(v=>{let f=(1n<<BigInt(p))-1n;for(let i=0;i<n;i++)f&=~(1n<<BigInt((p-(2*(s*i+c*v[i]))%p)%p));return f;})))));
let C=[];for(let a=0;a<n;a++)for(let b=0;b<n;b++)for(let rev=0;rev<2;rev++)C.push([a,b,rev]);const bounds=(k,pre)=>pre?[0,k-1]:[k,n-2];
function ok(s,c){const V=W.map((w,i)=>w[s%P[i]][c%P[i]]);const f=(r,e,k,pre)=>{let [a,b]=bounds(k,pre);return a>b?-1n:r[e][a]&r[e][b];};if(V.some(r=>r.some(w=>w.some(a=>!a))))return null;
return C.find(([a,b,v])=>V.every(r=>(f(r,0,a,1)&f(r,1,b,!v))&&(f(r,0,a,0)&f(r,1,b,!!v))));}
let res=onlyDiv?{base,free:true}:{base};for(let s=base;s<=limit;s+=base){if(!res.free)for(let c=1;c<s;c+=2){let w=ok(s,c);if(w){res.free=[s,c,w];break;}}if(!res.div)for(let c of divisors(s)){let w=ok(s,c);if(w){res.div=[s,c,w];break;}}if(res.div&&res.free)break;}return res;};
for(const [n,lim] of [[19,15015],[21,19635],[23,19635],[25,165165],[27,285285],[29,2807805]])
 console.log(n,scan(n,lim,n>=27));
```

These are exact wheel minima; actual prime realizations are not claimed.
