# Full sixteen-million position register stays narrow under the old eight tests

The [rank-ten-million jump-window certificate](https://github.com/eliottcassidy2000/math/blob/4a45d7801f8d639c7224ac5bb09448b7fb4ce932/research/gauss-gilbreath-row238-eight-prime-zero-delay-jump-window.md) proves exact row-238 cooling on a local window. A separate full forward scan under Q={3,5,7,11,13,61,809,5897} now checks **all 16,777,216 coarse half-gap bands**: the absolute position is forced at the end to **310,248,343**, no endpoint supplied. There are at most **five** simultaneously reachable positions and at most **29** consecutive nonsingleton cuts. This is an exact position bound, not a bound on the number of histories or on the height of any later difference row.

The recurrence preserves all forward paths (including future dead ends); it does not use future bands. At each return to a singleton one may independently backward-prune that closed block. There are 2,872,357 maximal episodes of nonsingleton cuts, containing 4,754,381 nonsingleton cuts in all. In 1,377,388 such episodes a genuine ambiguity remains after the backward pass; no block has more than 18 ambiguous cuts after pruning. Therefore the full-tape row compilation can factor into singleton-delimited charts of length ≤30, with no unbounded open-position episode. The extra historical state needed by an integer absolute-difference row is still essential.

## Replay
```js
const N=16777216,W=330000000,s=new Uint8Array((W>>1)+1),
 P=new Uint32Array(N+1),h=new Uint8Array(N);
let k=0;
for(let p=3;p<W&&k<=N;p+=2)if(!s[p>>1]){
 P[k]=p;if(k)h[k-1]=(p-P[k-1])/2;k++;
 if(p*p<W)for(let j=p*p;j<W;j+=2*p)s[j>>1]=1;
}
if(k!==N+1)throw Error(k);
const Q=[3,5,7,11,13,61,809,5897],M=915915,mask=new Uint8Array(M).fill(1);
for(let q of Q.slice(0,6))for(let j=0;j<M;j+=q)mask[j]=0;
const pass=p=>p<6000?Q.every(q=>q===p||p%q):mask[p%M]&&p%809&&p%5897;
const d=x=>x<3?0:((x-3)>>1&1)?-1:1;
let A=[0],B=[],start=-1,L=[],peak=0,width=0,nMulti=0,maxF=0,blocks=0,live=0;
for(let i=0;i<N;i++){
 let n=P[i+1],s=d(h[i]);B.length=0;
 for(let u of A)for(let v=u+Math.min(0,s);v<=u+Math.max(0,s);v++)
  if(v!==B.at(-1)&&pass(n+4*v))B.push(v);
 [A,B]=[B,A];peak=Math.max(peak,A.length);
 if(A.length>1){
  nMulti++;if(start<0){start=i;L=[[0]];}
  L.push(A.slice());width=Math.max(width,i-start+1);
 }else if(start>=0){
  blocks++;let cur=[0],count=0;
  for(let j=i;j>=start;j--){
   let dd=d(h[j]);cur=L[j-start].filter(u=>cur.includes(u)||cur.includes(u+dd));
   count+=+(cur.length>1);
  }
  live+=+(count>0);maxF=Math.max(maxF,count);start=-1;
 }
}
if(String([P[N],A.join(),peak,width,nMulti,maxF,blocks,live,start])!==
"310248343,0,5,29,4754381,18,2872357,1377388,-1")throw Error("position scan");
```
Reference primes are used to generate the coarse test fixture and center coordinates only. An equivalent absolute-position scan uses just the bands plus Q. It infers the ending position but does not verify full row 238 or indefinite renewal.
