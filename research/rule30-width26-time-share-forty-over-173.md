# Rule 30 width 26: a certified 40/173 elapsed-share bound

Under the alternating-center condition, let K count three-zero gaps and L the observed duration of a complete interval (so a size-three gap costs four samples). At width 26:
```
173K − 10L <= 942.
```
The asymptotic elapsed share 4K/L is therefore at most **40/173**, strictly below the [exact width-25 rate 6/25](https://github.com/eliottcassidy2000/math/blob/ec48fbd5ad8701735e7336205d9db60b31401b88/research/rule30-width25-exact-time-rate-and-gap-refinement.md). The bound is sharp for the enlarged width-23 product model, not asserted sharp for the exact width-26 strip or the actual singleton.

## New cuts

Start from the linked 10,507-state product (ending at the gap-share 13/69 certificate). Insert [Hadamard's unconditional width-26 factor](https://github.com/eliottcassidy2000/math/blob/bc79377d5a96efded25add9a9d30fd813d352d3c/research/hadamard-rule30-width26-unrestricted-79-sample-cut.md) `1341113414111341134111341`. This alone gives a sharp product-model elapsed share of 32/137. The five additional rejected witnesses, tested from **all width-24 states**, give the following raw first-failure samples and complete gap factors:

- `1111134111134111134113411134141341113414111341413411341113414111341413411341113414111341`: 95; insert `11111341111341111341134111341413`.
- `1111134111134113411134141341113414111341413411341113414111341413411341113414111341`: 78; insert `11111341111341134111341413`.
- `1111134113411134141341113414111341413411341113414111341413411341113414111341`: 61; insert `11111341134111341413`.
- `1134141341113414111341413411341113414111341413411341113414111341`: 82; insert `1134141341113414111341413`.
- `113414111341413411341113414111341413411341113414111341`: 117; insert `113414111341413411341113414111341413`.

All factors are necessary exclusions for width 26, since projection to width 24 only makes the exterior freer. In the final 10,562-state, 19,217-edge product, integer relaxation of the weight 173·1{gap=3}−10(gap+1) yields maximum potential 942. The equality walk from state 10554 is `111113411113411113411341113414111341413411341113414111341` (10 three-zero gaps, 173 samples). The lower certificate is only a walk in the product model.

## Replay from the previous product

Let G denote the previous 10,507-state gap-refinement product (not its 10,315-state ancestor). The gap-factor exclusion routine and the raw width-24 scan below verify all further cuts other than Hadamard's, whose independent replay is linked above.

```js
function fullScan(word,start,L) {
 const W=24,H=1<<(W-1),N=H*2,M=N-1,F=(s,c,e)=>(((s<<1)|c)^(s|((s>>>1)|(e?H:0))))&M;
 const b=[...word].flatMap(g=>[1,...Array(+g).fill(0)]),A=new Uint8Array(N>>>3);
 let P=new Uint32Array(N),Q=new Uint32Array(N),k=N;const cnt=[];
 for(let j=0;j<L;j++){
  A.fill(0);let n=0,bit=b[(j+start)%b.length];
  for(let i=0;i<k;i++){
    const s=j?P[i]:i;
    if((s&1)!==bit)continue;
    let x=F(s,0,0),y=F(s,0,1);
    {let z=F(x,1,0),d=z>>>3,v=1<<(z&7);if(!(A[d]&v)){A[d]|=v;Q[n++]=z}}{let z=F(x,1,1),d=z>>>3,v=1<<(z&7);if(!(A[d]&v)){A[d]|=v;Q[n++]=z}}{let z=F(y,1,0),d=z>>>3,v=1<<(z&7);if(!(A[d]&v)){A[d]|=v;Q[n++]=z}}{let z=F(y,1,1),d=z>>>3,v=1<<(z&7);if(!(A[d]&v)){A[d]|=v;Q[n++]=z}}
  }
  [P,Q]=[Q,P];k=n;cnt.push(n);if(!n)break;
 }
 return cnt;
}

const cut=function cut(D,b){const Q=[0],seen=new Map([[0,0]]),N=[],L=b.length,T=Array.from({length:L},(_,i)=>Array.from({length:4},(_,k)=>{let s=b.slice(0,i)+(k+1);if(s.endsWith(b))return -1;while(!b.startsWith(s))s=s.slice(1);return s.length;}));for(let i=0;i<Q.length;i++){let j=Math.floor(Q[i]/L),p=Q[i]%L;N.push(D[j].map((v,g)=>{const k=T[p][g];if(v<0||k<0)return -1;const z=v*L+k;if(!seen.has(z)){seen.set(z,Q.length);Q.push(z);}return seen.get(z)}));}return N;};
const tests=[["1111134111134111134113411134141341113414111341413411341113414111341413411341113414111341",95,"11111341111341111341134111341413"],["1111134111134113411134141341113414111341413411341113414111341413411341113414111341",78,"11111341111341134111341413"],["1111134113411134141341113414111341413411341113414111341413411341113414111341",61,"11111341134111341413"],["1134141341113414111341413411341113414111341413411341113414111341",82,"1134141341113414111341413"],["113414111341413411341113414111341413411341113414111341",117,"113414111341413411341113414111341413"]];
G=cut(G,"1341113414111341134111341");
if(G.length!==10460)throw Error("initial product");
const bits=w=>[...w].map(g=>"1"+"0".repeat(+g)).join("");
for(const [w,n,b] of tests){
 let a=fullScan(w,0,n);if(a.length!==n||a.at(-1)!==0)throw Error("raw cut");
 if(bits(w.repeat(12)).slice(0,n)!==(bits(b)+"1").slice(0,n))throw Error("prefix");
 G=cut(G,b);
}
if(G.length!==10562||G.flat().filter(x=>x>=0).length!==19217)throw Error("graph");
const P=new Int32Array(G.length);
for(let done=false,i=0;!done;i++){if(i>100)throw Error("potential");done=true;
 for(let u=0;u<G.length;u++)for(let g=1;g<=4;g++){const v=G[u][g-1];
  if(v>=0&&P[v]<P[u]+173*(g===3)-10*(g+1)){P[v]=P[u]+173*(g===3)-10*(g+1);done=false;}
 }}
if(Math.max(...P)!==942)throw Error("potential peak");
let u=10554,K=0,L=0;
for(const g of "111113411113411113411341113414111341413411341113414111341"){u=G[u][+g-1];K+=g==="3";L+=+g+1;}
if(u!==10554||K!==10||L!==173||173*K!==10*L)throw Error("cycle");
```
