# A sharp apex guard and exact screen projection with pinned ends

For a four-site row `(u,x,y,v)` of nonnegative integral heights, write `d=|y−x|`. After three absolute-difference steps the apex is
`W=|g_d(x−u)−g_d(y−v)|`, where `g_d(t)=||t|−d|`.

**Sharp guard.** On the orientation `y=x+s*d`, with s=±1, the unrestricted set of attainable apex heights is exactly
`{w : 0≤w≤|s*d+u−v|, w≡s*d+u−v mod 2}`.
With unknown orientation, the union has cap `d+|u−v|` and that same parity. In particular, if u=v and d=0, test equality of the two arm heights directly: no shared label is needed to compute the apex, even if any protocol that only pools by labels requires several bits. This is a projected-height check, not a claim about reconstructing the two arm values or transporting them to a neighboring cone.

*Proof.* The function g_d is 1-Lipschitz, and g_d(z)≡z−d mod 2 on integers. For x sufficiently large the signed difference is exactly −(s*d+u−v), so the cap is attained. To get the smallest permitted height it suffices to find a real zero of the signed difference on the feasible ray. By reversing the four sites assume s=+1. If u+v≥d, take x=(u+v−d)/2: the arguments of g_d are opposite. If u+v<d, at x=v the right arm vanishes and the left is positive; at x=u+d it is the left arm that vanishes and the right is positive. Along the integer ray the signed difference changes by at most 2 per step and has fixed parity. Bracketing the real zero by consecutive integers therefore attains 0 or 1 as required: if both integer endpoint values are on the same side of zero, the Lipschitz bound on the two distances to the intervening zero gives at least one absolute value ≤1. From such a minimum to the eventual maximum, the absolute values cannot skip a permitted height.

**Exact strengthening with unary arithmetic screens.** Fix d and an orientation. Do not enumerate pairs. Intersect the x screen with the y screen translated by −s*d, and impose x≥max(0,−s*d). Split the resulting interval at
`u−d, u, u+d, v−s*d−d, v−s*d, v−s*d+d`.
On each of at most seven pieces, all four intermediate arm quantities `|x−u|, |y−v|, g_d(x−u), g_d(y−v)` are affine integral functions. The signed difference of the last two has slope 0 or ±2; split once more at its real zero to obtain an affine apex. Pull back every required interval-plus-residue screen (including the apex screen) via these affine functions. For a nonconstant coefficient b, the congruence `b*x ≡ c mod m` is either impossible or one residue modulo `m/gcd(b,m)`; constants and singleton screens can be tested directly. The generalized CRT plus interval intersection leaves one finite arithmetic progression per piece or nothing. Its affine image is the exact allowed apex progression. Thus there are at most 14 progression pieces per orientation for a fixed d, independently of the height ranges; d itself still has to be selected or swept. Endpoint duplication can be ignored or avoided by making pieces half-open over the integers.

**Consecutive-prime replay.** Use centered gcd/Pascal/range screens on half-gaps, odd primes below 100,000 and row depths 1–48. On 10,676 windows both outer screens are singleton. Pool exact two-arm marginals at the same d, then apply the original apex screen. Over all d this widens the apex set in 51 windows. The sharp guard restores the exact four-site projected set in 47 of them, all 11 with both outer screens zero. Counting (window,d) separately, 504 fibers widen and the guard alone fixes 138 of them. The exact projection here is of the **screened four-site model**, not the unique actual gap history. A remainder is 48,109–48,179 at depth 2, where the left and right ends are 0 and 5: pooling adds 3 and 9; the guard deletes 9 but not 3. The exact arithmetic projection deletes both.

Compare the [rectangular pooling model](https://github.com/eliottcassidy2000/each-problem/blob/ef688f0fa52a29ee4c9efd9957a1fa907a8c9222/gilbreath/shared-mark-conflict-graph-and-multibit-prime-windows.md) and the [across-fold seam atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/cross-fold-seams/README.md). The third read is an arithmetic relation, not a smaller common label. These are local results; they do not bound the infinite Gilbreath wall.

### Reproduction (Node.js)

```js
let tests=0;
for(let u=0;u<=24;u++)for(let v=0;v<=24;v++)for(let d=0;d<=40;d++)for(const s of [-1,1]){
 const h=d*s+u-v,F=new Set,lo=Math.max(0,-d*s),g=z=>Math.abs(Math.abs(z)-d);
 const end=Math.max(lo,u+d,v-d*s+d)+1;
 for(let x=lo;x<=end;x++)F.add(Math.abs(g(x-u)-g(x+d*s-v)));
 const expect=[];for(let w=Math.abs(h)%2;w<=Math.abs(h);w+=2)expect.push(w);
 if(F.size!==expect.length||!expect.every(w=>F.has(w)))throw Error([u,v,d,s]);tests++;
}
console.log({sharpCases:tests});
const N=100000,T=48, mark=new Uint8Array(N), primes=[];
for(let j=2;j<N;j++)if(!mark[j]){if(j>2)primes.push(j);for(let k=j*j;k<N;k+=j)mark[k]=1;}
let z=primes.slice(1).map((p,i)=>(p-primes[i])/2);
const abs=Math.abs,gcd=(a,b)=>b?gcd(b,a%b):abs(a);
function screens(t){return z.slice(0,z.length-t).map((v,i)=>{let G=0,lo=v,hi=v,b=0;for(let j=0;j<=t;j++){let w=z[i+j];G=gcd(G,w-v);lo=Math.min(lo,w);hi=Math.max(hi,w);if((j&t)===j)b^=w;}if(!G)return [0];let ret=[];for(let k=(b&(G&-G))?G:0;k<=hi-lo;k+=2*G)ret.push(k);return ret;});}
const S=Array.from({length:T+4},(_,i)=>screens(i));
let summary={}, first={};
for(let t=1;t<=T;t++)for(let i=0;i+3<S[t].length;i++){
 const [U,X,Y,V]=S[t].slice(i,i+4);if(U.length!==1||V.length!==1)continue;
 const u=U[0],v=V[0], M=S[t+1],B=S[t+2],F=S[t+3][i];
 const tag=(u===0&&v===0)?"zero":"other";
 const s=summary[tag]??={sites:0,loose:0,exactAfterGuard:0,stillLoose:0,fiberLoose:0,fiberFixed:0};
 s.sites++;
 const a=new Map;
 for(const x of X)for(const y of Y){
  const d=abs(x-y),k=abs(x-u),j=abs(y-v),l=abs(k-d),r=abs(j-d);
  if(!M[i].includes(k)||!M[i+1].includes(d)||!M[i+2].includes(j)||!B[i].includes(l)||!B[i+1].includes(r))continue;
  const b=a.get(d)??{L:new Set,R:new Set,E:new Set};
  b.L.add(l);b.R.add(r);if(F.includes(abs(l-r)))b.E.add(abs(l-r));a.set(d,b);
 }
 const exact=new Set,loose=new Set,guard=new Set;
 for(const [d,b] of a){
   for(const w of b.E)exact.add(w);
   let sp=false, sf=false; for(const l of b.L)for(const r of b.R){
     const w=abs(l-r);if(!F.includes(w))continue;loose.add(w);if(!b.E.has(w))sp=true;
     if(w<=d+abs(u-v)&&(w-d-u+v)%2===0){guard.add(w);if(!b.E.has(w))sf=true;}
   }
 if(sp)s.fiberLoose++;if(sp&&!sf)s.fiberFixed++;
 }
 if([...exact].some(w=>!guard.has(w)))throw Error("unsound");
 if(loose.size>exact.size){s.loose++;if(guard.size===exact.size)s.exactAfterGuard++;else{s.stillLoose++;first[tag]??={t,i,u,v,X,Y,exact:[...exact],loose:[...loose],guard:[...guard],primes:primes.slice(i,i+t+5)};}}
}
console.log({summary,first});
```
