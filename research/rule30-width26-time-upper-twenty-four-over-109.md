# Rule 30 width 26: elapsed share at most 24/109

Start with the [exact width-25 subset graph](https://github.com/eliottcassidy2000/math/blob/f6e8c154fcf8f751aed76f56c4a3ea3ccf2adeb3/research/hadamard-rule30-width25-exact-both-rates-and-critical-cycles.md) and the three [5/22 cuts](https://github.com/eliottcassidy2000/math/blob/011c32488d2ee1e9cc14f3f71e59e26b182dd4f4/research/hadamard-rule30-width27-exact-gap-share-and-width26-time-bound.md). Four additional unconditional width-26 cuts give a product with **23,760 states and 41,840 transitions** and the certified interval bound
```
109K - 6L <= 595.
```
Here K counts three-zero gaps and L is sampled elapsed time. Thus the limiting elapsed share 4K/L is at most **24/109**, improving 5/22. This remains conditional on center alternation. It is sharp for the product model, not established sharp for the actual width-26 strip.

For each periodic candidate, start with all width-24 states, run 24 samples and extend every survivor by all four outer assignments. This is an enlargement of the bank of physically possible width-26 states. Continue enforcing the same tape at width 26. The following scans empty even this enlarged bank; the complete gap factor necessarily containing the failure is in the last column:

- `111341111341134111341411134111`: first empty sample 63, forbid `111341111341134111341`.
- `111341113414111341413411341113414111341113414`: first empty sample 77, forbid `1113411134141113414134113`.
- `34113424414134113411134141113411`: first empty sample 84, forbid `341134244141341134111341`.
- `1113414111341413411341113414111341113414`: first empty sample 62, forbid `11134141113414134113`.

The product equality walk `11134141113411341113414111341113414` from vertex 23120 has six marked gaps in 109 samples. It still fails to lift: its stable phase-zero banks have 2461 states at width 24 and 3234 at width 25, and the width-26 bank from all one-bit extensions of the latter empties at sample 68. This last diagnosis needs the projected bank; the four cuts above do not.

## Replay

Use the exact width-25 graph E from Hadamard's replay. Insert the old cuts in the given order for the displayed vertex numbering. This replay covers all new unconditional cuts and the rate certificate; the stable-bank diagnosis uses [the earlier dense and sparse lift routines](https://github.com/eliottcassidy2000/math/blob/ec48fbd5ad8701735e7336205d9db60b31401b88/research/rule30-width25-exact-time-rate-and-gap-refinement.md) extended to the new word.

```js
const cut=function cut(D,b){const Q=[0],seen=new Map([[0,0]]),N=[],L=b.length,T=Array.from({length:L},(_,i)=>Array.from({length:4},(_,k)=>{let s=b.slice(0,i)+(k+1);if(s.endsWith(b))return -1;while(!b.startsWith(s))s=s.slice(1);return s.length;}));for(let i=0;i<Q.length;i++){let j=Math.floor(Q[i]/L),p=Q[i]%L;N.push(D[j].map((v,g)=>{const k=T[p][g];if(v<0||k<0)return -1;const z=v*L+k;if(!seen.has(z)){seen.set(z,Q.length);Q.push(z);}return seen.get(z)}));}return N;};
function hyb(word,W=26,warm=24,L=300){
 const w=24,N=2**w,H=2**(w-1),M=N-1;
 const b=[...word].flatMap(g=>[1,...Array(+g).fill(0)]),A=new Uint8Array(N>>>3);
 let P=new Uint32Array(N),Q=new Uint32Array(N),k=N;const cnt=[];
 let F=(s,c,e)=>(((s<<1)|c)^(s|((s>>>1)|(e?H:0))))&M;
 for(let j=0;j<warm;j++){
  A.fill(0);let n=0,bit=b[j%b.length];
  for(let i=0;i<k;i++){
    const s=j?P[i]:i;if((s&1)!==bit)continue;let x=F(s,0,0),y=F(s,0,1);
    {let z=F(x,1,0),d=z>>>3,v=1<<(z&7);if(!(A[d]&v)){A[d]|=v;Q[n++]=z}}{let z=F(x,1,1),d=z>>>3,v=1<<(z&7);if(!(A[d]&v)){A[d]|=v;Q[n++]=z}}{let z=F(y,1,0),d=z>>>3,v=1<<(z&7);if(!(A[d]&v)){A[d]|=v;Q[n++]=z}}{let z=F(y,1,1),d=z>>>3,v=1<<(z&7);if(!(A[d]&v)){A[d]|=v;Q[n++]=z}}
  }
  [P,Q]=[Q,P];k=n;cnt.push(n);if(!n)return cnt;
 }
 let S=[];for(let i=0;i<k;i++)for(let v=0;v<2**(W-w);v++)S.push(P[i]+v*N);
 const H2=2**(W-1),M2=2**W-1;F=(s,c,e)=>(((s<<1)|c)^(s|((s>>>1)|(e?H2:0))))&M2;
 for(let j=warm;j<L;j++){
  let C=new Set(),bit=b[j%b.length];
  for(const s of S){if((s&1)!==bit)continue;const x=F(s,0,0),y=F(s,0,1);
   C.add(F(x,1,0));C.add(F(x,1,1));C.add(F(y,1,0));C.add(F(y,1,1));
  }
  cnt.push(C.size);if(!C.size)break;S=[...C];
 }
 return cnt;
}
let D=E;
for(const g of ["1341113414111341134111341","1113411341113414111341413","4113411134141113411134141113414134113"]) D=cut(D,g);
if(D.length!==23664)throw Error("old product");
const bits=w=>[...w].map(g=>"1"+"0".repeat(+g)).join("");
for(const [word,n,b] of [["111341111341134111341411134111",63,"111341111341134111341"],["111341113414111341413411341113414111341113414",77,"1113411134141113414134113"],["34113424414134113411134141113411",84,"341134244141341134111341"],["1113414111341413411341113414111341113414",62,"11134141113414134113"]]){
 const a=hyb(word,26,24,n);if(a.length!==n||a.at(-1)!==0)throw Error("raw cut");
 if(bits(word.repeat(12)).slice(0,n)!==(bits(b)+"1").slice(0,n))throw Error("prefix");
 D=cut(D,b);
}
if(D.length!==23760||D.flat().filter(x=>x>=0).length!==41840)throw Error("product");
const P=new Int32Array(D.length);
for(let done=false,i=0;!done;i++){if(i>100)throw Error("potential");done=true;
 for(let u=0;u<D.length;u++)for(let g=1;g<=4;g++){const v=D[u][g-1];
  if(v>=0&&P[v]<P[u]+109*(g===3)-6*(g+1)){P[v]=P[u]+109*(g===3)-6*(g+1);done=false;}
 }}
if(Math.max(...P)!==595)throw Error("peak");
let j=23120,K=0,L=0;
for(const g of "11134141113411341113414111341113414"){j=D[j][+g-1];K+=g==="3";L+=+g+1;}
if(j!==23120||K!==6||L!==109)throw Error("cycle");
```
