# A 46-sample suffix lowers the width-26 elapsed-share bound to 8/35

The [raw 79-sample cut](https://github.com/eliottcassidy2000/math/blob/bc79377d5a96efded25add9a9d30fd813d352d3c/research/hadamard-rule30-width26-unrestricted-79-sample-cut.md) contains a smaller marked obstruction:
    
    111341134111341

Delete its first ten complete gaps (33 sample intervals). This suffix needs only **46 sampled bits** including the two marks. Starting from **all** 26-bit strip states, the last five continuation counts are 1150, 1275, 1446, 1694, 0. Hence its first 45 samples are feasible, but the final mark is impossible. The replay below uses an exact width-26 bitset, not a widened or stable projected bank. This is a shorter transferable cut, not a shortest-factor claim.

Add the suffix to the [10,548-state 3/13 product](https://github.com/eliottcassidy2000/math/blob/a0168719ae51b4565ee5ecf3dafca49649f66d07/research/euler-rule30-width26-47-sample-cut-and-three-over-thirteen.md), which already includes the [18-gap cut](https://github.com/eliottcassidy2000/math/blob/0b6cfa4cd6e88fbdb8aca1805918303ff13613e9/research/rule30-width25-raw-cut-of-forty-over-173-witness.md). The new product has 10,551 vertices and 19,190 edges. Let K count three-zero gaps and L count elapsed zero-center sample intervals over a complete-gap interval. Then

    35 K − 2 L ≤ 194.

In particular the asymptotic elapsed share of these gaps is at most **8/35**, down from 3/13. A tight product cycle is `3414134111341411134111` from state 8214. It has four three-zero gaps in 70 intervals. The result is sharp for this product, not necessarily for the exact width-26 strip. A bound for alternating-center strips does not establish alternation or its impossibility in the single-impulse orbit.

## Replay

Use the complete bitset transfer from the all-state start. At each sample, filter by the marked bit and union all four genuine two-update continuations. The two bitsets take 16 MiB total at width 26.

```js
function exact(start,stop,w=26){
 const word="1341113414111341",bits=[...word].flatMap(g=>[1,...Array(+g).fill(0)]);
 const N=2**w,H=N/2,M=N-1,F=(s,c,e)=>(((s<<1)|c)^(s|((s>>>1)|e)))&M;
 let A=new Int32Array(N>>>5),B=new Int32Array(N>>>5);A.fill(-1);const out=[];
 for(let j=start;j<stop;j++){
  let n=0;B.fill(0);const parity=bits[j%bits.length]?0xaaaaaaaa:0x55555555;
  for(let i=0;i<A.length;i++){
   let u=A[i]&parity;
   while(u){
    const s=32*i+31-Math.clz32(u&-u),a=F(s,0,0),b=F(s,0,H);u&=u-1;
    let z=F(a,1,0),k=z>>>5,q=1<<(z&31);if(!(B[k]&q)){B[k]|=q;n++}
    z=F(a,1,H);k=z>>>5;q=1<<(z&31);if(!(B[k]&q)){B[k]|=q;n++}
    z=F(b,1,0);k=z>>>5;q=1<<(z&31);if(!(B[k]&q)){B[k]|=q;n++}
    z=F(b,1,H);k=z>>>5;q=1<<(z&31);if(!(B[k]&q)){B[k]|=q;n++}
   }
  }
  [A,B]=[B,A];out.push(n);if(!n)break;
 }
 return out;
}
const s=exact(33,79,26);
if(s.length!==46||s.slice(-5).join()!=="1150,1275,1446,1694,0")throw Error("raw suffix");
const b="111341134111341", old="1341113414111341134111341";
const elapsed=w=>[...w].reduce((n,g)=>n+ +g+1,0);
if(old.slice(10)!==b||elapsed(old.slice(0,10))!==33||elapsed(b)!==45)throw Error("address");
```

Starting from G at the end of the cited 3/13 replay, build D and check an integer potential and a tight closed walk:

```js
function cut(D,b){const Q=[0],seen=new Map([[0,0]]),N=[],L=b.length,T=Array.from({length:L},(_,i)=>Array.from({length:4},(_,k)=>{let s=b.slice(0,i)+(k+1);if(s.endsWith(b))return -1;while(!b.startsWith(s))s=s.slice(1);return s.length;}));for(let i=0;i<Q.length;i++){let j=Math.floor(Q[i]/L),p=Q[i]%L;N.push(D[j].map((v,g)=>{const k=T[p][g];if(v<0||k<0)return -1;const z=v*L+k;if(!seen.has(z)){seen.set(z,Q.length);Q.push(z);}return seen.get(z)}));}return N;}
const D=cut(G,"111341134111341");
if(D.length!==10551||D.flat().filter(v=>v>=0).length!==19190)throw Error("graph");
const P=new Int32Array(D.length);
for(let t=0;;t++){
 let dirty=false;if(t>100)throw Error("bound did not stabilize");
 for(let u=0;u<D.length;u++)for(let g=1;g<=4;g++){
  const v=D[u][g-1],z=P[u]+35*(g===3)-2*(g+1);
  if(v>=0&&P[v]<z){P[v]=z;dirty=true;}
 }
 if(!dirty)break;
}
if(Math.max(...P)!==194)throw Error("potential");
let u=8214,k=0,n=0;
for(const g of "3414134111341411134111"){u=D[u][+g-1];k+=g==="3";n+=+g+1;}
if(u!==8214||k!==4||n!==70||35*k!==2*n)throw Error("tight cycle");
```
