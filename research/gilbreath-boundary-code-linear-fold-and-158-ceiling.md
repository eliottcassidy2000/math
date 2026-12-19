# Linear-time boundary parity optimization certifies the two-batch ceiling

The [non-dyadic guard](./gilbreath-binary-guard-nondyadic-parity-code-158.md) minimizes renewed pulses over the full periodic boundary code. Its syndrome DP is exponential in the codimension. The same objective has an exact **O(M)** dyadic folding algorithm for every batch length k, with M the next power of two. Applying it at prime 299,903 with cap 64 certifies that the maximum of the **two-batch guarantee using this relaxation and the existing pulse price** is 158. The splits are 62+96, 63+95 and 95+63.

Let H=M/2 and pair each phase i with i+H. When k≤H, any word in ker(Δ^k) also lies in ker(Δ^H); Δ^H=1+S^H forces identical halves. One can therefore add their costs as functions of their common bit and solve the length-H problem with k unchanged. When k>H, Δ^k=Δ^(k−H)(1+S^H); the XOR of the halves must lie in the length-H kernel at k−H. Conditional on each bit of that XOR, the two original bits have only two possible joint assignments. Replace them by the cheaper one. The endpoints k=0 and k=M respectively force all zeros and allow all bits. The total work after tabulating phase costs is M+M/2+…=O(M); making a particular solution is a separate operation.

The replay covers all feasible first batches: k≥181 cannot pay its pulse bill once k=180 fails, since the price increases. The second batch uses precisely the original strict reserve rule. This certifies optimality only for this relaxed two-batch method, not for capped append paths refined by reachable boundary phases, nor for arbitrary length or actual future primes.

```js
function checkpoint(){
const N=299903,A=new Uint8Array(N+1),P=[];for(let p=2;p<=N;p++)if(!A[p]){if(p>2)P.push(p);for(let j=p*p;j<=N;j+=p)A[j]=1}
const B=new Uint16Array(P.length);let D=0;for(let j=1;j<P.length;j++){let c=(P[j]-P[j-1])/2;D=0;for(let i=0;i<j;i++){const a=c;c=Math.abs(c-B[i]);B[i]=a;if(a>1)D=i+1;}}
return Array.from(B.subarray(D,P.length-1));
}
const price=k=>2**Math.floor(Math.log2(k))*62+(k-1)*(k+2)/2;

function solve(C,k){
 const M=C.length;
 if(k===0)return C.reduce((s,p)=>s+p[0],0);
 if(k===M)return C.reduce((s,p)=>s+Math.min(...p),0);
 const H=M/2,B=[];
 for(let i=0;i<H;i++){
  const [a,b]=C[i],[c,d]=C[i+H];
  B.push(k<=H?[a+c,b+d]:[Math.min(a+c,b+d),Math.min(a+d,b+c)]);
 }
 return solve(B,k<=H?k:k-H);
}
function reserve(u,k){
 const M=2**Math.ceil(Math.log2(k));
 let v=u;for(let r=0;r<k;r++){const w=[0];for(const x of v)w.push(w.at(-1)^x);v=w;}
 const C=Array.from({length:M},()=>[0,0]);
 for(let i=0;i<v.length;i++)C[i%M][v[i]^1]++;
 return solve(C,k);
}
function run(B,k){
let a=0,c=0;while(c<=price(k)&&a<B.length)c+=B[a++];if(c<=price(k))return;
const lo=reserve(B.slice(a),k);let j=0;while(price(j+1)<lo)j++;
return [k,a,lo,j,k+j]
}

const B=checkpoint(),results=[];
for(let k=1;k<=180;k++){const r=run(B,k);if(r)results.push(r);}
if(run(B,180)||Math.max(...results.map(x=>x[4]))!==158)throw results;
if(JSON.stringify(results.filter(x=>x[4]===158))!=="[[62,7907,8708,96,158],[63,8023,8569,95,158],[95,17260,4034,63,158]]")throw results;
```
