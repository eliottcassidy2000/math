# The 64 elementary rules with a left-moving front: width-16 basin census

The [Rule 30 width-16 phase law](https://github.com/eliottcassidy2000/math/blob/3ec95059fd8e2c42c74269b4852adb065c693e03/research/rule30-sixteen-cell-collar-basin-eight-read-phase.md) can be tested against every elementary rule admitting the same moving-front setup. The conditions are f(000)=0 and f(001)=1, giving the 64 Wolfram codes 4j+2. For any finite seed with leftmost site marked, the endpoint advances one place left per step. In front-relative coordinates the new bit at offset j reads offsets j−2,j−1,j. Thus each rule acts on the 32768 collars of width 16 with offset zero equal to 1.

## Exact results

- **Eight** rules are permutations. **Seventeen** have only one cycle and thus one basin. Their cycle-length counts are nine fixed points, five period-two cycles, two period-four cycles, and one period-sixteen cycle (one cycle per rule).
- **Rules 30 and 118** are the only one-basin rules with period four at this width; both have maximum entry time 19. These are not identical basin graphs: respectively 12 and 4 states first enter the cycle after just one step. Rule 110 has the longest transient of the census, 31.
- The maximum cycle period is 512, attained only by Rules **86 and 106**. This is a finite moving-collar period, not a temporal period at a fixed location.
- Linear controls: Rule 90 has 4096 cycles of length 8; Rule 150 has 2048 cycles of length 16. More generally, their moving-front maps on width w are I+S² and I+S+S². In characteristic two, the 2^k-th iterate is I+S^(2·2^k) and I+S^(2^k)(I+S)^(2^k), respectively. Since the leading bit is 1, a shift is zero on such a prefix exactly when its order reaches w. This gives every collar's period at every width.

For invertibility, each coordinate conditioned on its two earlier bits is a map on one bit. If each is a permutation, triangular inversion works. Conversely at width 16 any of the three nonzero two-bit contexts occurs with leading bit 1 at the far-right coordinate. A constant map there merges two full input collars differing only at the last coordinate. The fourth context, 00, is a permutation by the boundary conditions.

The replay counts cycles and entry depths in finite functional graphs. Exactly one basin at width 16 does **not** imply one basin at all widths, nor any conclusion about the center prizes.

```js
function census(r,w){
const n=1<<w, mask=n-1, seen=new Int8Array(n), D=new Uint32Array(n), L={}, B=[];
const ops=Array.from({length:8},(_,k)=>k).filter(k=>r>>k&1);
function F(x){const b=x<<1,a=x<<2;let v=0;for(const k of ops)v|=(k&4?a:~a)&(k&2?b:~b)&(k&1?x:~x);return v&mask;}
for(let x=1;x<n;x+=2){if(seen[x])continue;let z=x, W=[];
while(!seen[z]){seen[z]=1;W.push(z);z=F(z);}
if(seen[z]===1){let at=W.indexOf(z),len=W.length-at;L[len]=(L[len]??0)+1;for(let j=at;j<W.length;j++)seen[W[j]]=2;B.push(W.slice(at));}
for(let i=W.length-1;i>=0;i--){let a=W[i];if(seen[a]===2)continue;D[a]=D[F(a)]+1;seen[a]=2;}
}
let transient=0;for(let v of D)transient=Math.max(transient,v);
return {r,L,transient,B:B.length===1?B[0]:[]};
}
const out=Array.from({length:64},(_,i)=>census(4*i+2,16));
const one=out.filter(x=>x.B.length).map(x=>[x.r,x.B.length,x.transient]);
if(JSON.stringify(one)!=="[[30,4,19],[50,1,15],[62,1,15],[70,2,15],[78,2,14],[110,16,31],[114,1,12],[118,4,19],[178,1,15],[198,2,15],[206,1,15],[222,1,15],[230,2,16],[238,1,15],[242,1,8],[246,2,8],[254,1,8]]")throw Error("single cycle");
for(const z of out){
 const n=Object.entries(z.L).reduce((n,[k,v])=>n+Number(k)*v,0);
 if((n===32768)!==(z.transient===0))throw Error("cycle partition");
 const r=z.r,m=(r>>2)&63, rev=[0,1,2].every(j=>((m>>(2*j))&1)!==((m>>(2*j+1))&1));
 if(rev!==(z.transient===0))throw Error("invertibility");
}
const big=out.filter(z=>Math.max(...Object.keys(z.L).map(Number))===512).map(z=>z.r);
if(String(big)!=="86,106"||out.some(z=>z.transient>31))throw Error("extreme");
```
