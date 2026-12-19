# A renewed guard certifies 142 capped appends at prime 299,903

The single-batch [binary suffix bound](https://github.com/eliottcassidy2000/abstract-structures/blob/42775245446f16504d6c437736c22f51982e1e0c/abstract-concepts/gilbreath-shared-binary-suffix-many-capped-appends.md) guarantees 127 appends of half-gaps at most 64 at this checkpoint. Combining it with the [exact dyadic lane budget](https://github.com/eliottcassidy2000/math/blob/c828d7ffede49b4fffd09b732a3321b61238bbe5/research/gilbreath-dyadic-binary-guard-renewal-exact-lane-budget.md) guarantees 142, for every order of those inputs.

First use a batch of 32. The old suffix begins at depth 8. Spend its first 2,512 pulses: this exceeds the cooling price 32·62+31·34/2=2,511. At depth 5,110 every one of the 32 new edges is binary, and the remaining old suffix has 10,307 pulses. The 32 residue lanes give a sum of complementary minima of **10,130** across the final suffix. This improves the coarse lower bound 5,154 because the unused old pulses are distributed across long alternating lanes. The next batch of 110 costs 64·62+109·112/2=10,072, strictly below the known reserve. Every one of the 32+110 successive apices is therefore binary.

Independent checks: taking a 16-batch leaves 11,547 pulses by the lane minimum, while a 64-batch leaves 6,527. These lead to total guarantees 138 and 135, respectively. No claim that 142 is the maximal guarantee. No claims about cap renewal indefinitely or about unconditional future prime gaps.

```js
const N=299903,A=new Uint8Array(N+1),P=[];
for(let p=2;p<=N;p++)if(!A[p]){
 if(p>2)P.push(p);
 for(let j=p*p;j<=N;j+=p)A[j]=1;
}
const B=new Uint16Array(P.length);let D=0;
for(let j=1;j<P.length;j++){
 let c=(P[j]-P[j-1])/2;D=0;
 for(let i=0;i<j;i++){const a=c;c=Math.abs(c-B[i]);B[i]=a;if(a>1)D=i+1;}
}
const n=P.length-1;
const price=k=>2**Math.floor(Math.log2(k))*62+(k-1)*(k+2)/2;
function read(k){
 let d=D,c=0;while(c<=price(k)&&d<n)c+=B[d++];
 if(c<=price(k))throw Error("no cooling");
 let lo=0,hi=0,W=0;
 for(let j=0;j<k;j++){
  let b=0,w=0,l=1;
  for(let i=d+j;i<n;i+=k){W+=B[i];b^=B[i];w+=b;l++;}
  lo+=Math.min(w,l-w);hi+=Math.max(w,l-w);
 }
 let more=0;while(price(more+1)<lo)more++;
 return [k,d,n,W,lo,hi,k+more];
}
const q=[16,32,64].map(read);
if(D!==8||JSON.stringify(q)!=="[[16,2294,25987,11691,11547,12162,138],[32,5110,25987,10307,10130,10779,142],[64,12240,25987,6771,6527,7284,135]]")throw Error(JSON.stringify(q));
console.log(q);
```
