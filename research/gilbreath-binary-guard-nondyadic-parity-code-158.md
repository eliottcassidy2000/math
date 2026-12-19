# The non-dyadic renewal is a parity-code optimization: 158 appends

The [142-append checkpoint](https://github.com/eliottcassidy2000/math/blob/748dbc41a64a727694cc7aba98fd88631e6a171b/research/gilbreath-prime-299903-binary-guard-142-two-stage-certificate.md) uses independent lanes after a power-of-two batch. For any batch size k, put M equal to the next power of two at least k. In the binary part the old word is Δ^k v, with Δ=1+S. A particular v is obtained by appending k times with boundary bit zero. Any other choice differs by z in the kernel of Δ^k. Because Δ^M=1+S^M, such a z is M-periodic (first extend by the monic recurrence). Its M phases obey the first M−k consecutive equations Δ^k z=0. Conversely these determine the last M−k phase bits from the first k; the solutions are exactly the periodic kernel, by dimension or by the same recurrence. There is no independence assumption on the phases.

Each phase has two costs: its number of ones in the particular solution and the complementary number. Minimize their sum by scanning phases and storing the least cost in each parity syndrome. Complexity is O(M·2^(M−k)) after obtaining the particular solution and counting its phases. The powers-of-two formula is codimension zero; k=M−1 has just one check, global XOR. Exact extrema here refer to the cooled binary suffix given only its old word; a particular capped prefix may make fewer boundary phases reachable, which only improves the lower guarantee.

At the genuine checkpoint **299,903** and cap 64, a first batch of **62** consumes 3,937 old pulses and guarantees renewed weight **8,708**. A further **96** appends cost 8,623 (strictly below the reserve), for a total of **158**. The 63+95 split also works: its reserve is 8,569 and the second batch costs 8,527. These are finite guarantees for arbitrary capped append lists, not for unrestricted actual future prime gaps.

The parity-code minimum was independently cross-checked against exhaustive append-boundary enumeration on 426 binary tapes with batch sizes through seven. Here is the integer replay for the checkpoint.
```js
function checkpoint(){
const N=299903,A=new Uint8Array(N+1),P=[];for(let p=2;p<=N;p++)if(!A[p]){if(p>2)P.push(p);for(let j=p*p;j<=N;j+=p)A[j]=1}
const B=new Uint16Array(P.length);let D=0;for(let j=1;j<P.length;j++){let c=(P[j]-P[j-1])/2;D=0;for(let i=0;i<j;i++){const a=c;c=Math.abs(c-B[i]);B[i]=a;if(a>1)D=i+1;}}
return Array.from(B.subarray(D,P.length-1));
}
const price=k=>2**Math.floor(Math.log2(k))*62+(k-1)*(k+2)/2;
function reserve(u,k){
const M=2**Math.ceil(Math.log2(k)),d=M-k;
if(u.length+k<M || d>15)throw Error("need a longer lane or small codimension");
let v=u;for(let r=0;r<k;r++){const w=[0];for(const x of v)w.push(w.at(-1)^x);v=w;}
const z=Array(M).fill(0),l=z.slice(),sig=z.slice();for(let i=0;i<v.length;i++){l[i%M]++;z[i%M]+=v[i];}
for(let r=0;r<d;r++)for(let j=0;j<=k;j++)if((j&k)===j)sig[r+j]^=1<<r;
let old=Array(1<<d).fill(Infinity);old[0]=0;
for(let i=0;i<M;i++){const neu=old.map((a,s)=>Math.min(a+z[i],old[s^sig[i]]+l[i]-z[i]));old=neu;}
return old[0];
}
function run(B,k){
let a=0,c=0;while(c<=price(k)&&a<B.length)c+=B[a++];if(c<=price(k))return;
const lo=reserve(B.slice(a),k);let j=0;while(price(j+1)<lo)j++;
return [k,a,lo,j,k+j]
}
const B=checkpoint();
const a=run(B,62),b=run(B,63);
if(JSON.stringify([a,b])!=="[[62,7907,8708,96,158],[63,8023,8569,95,158]]")
 throw Error(JSON.stringify([a,b]));
console.log(a,b);
```
