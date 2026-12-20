# The nine-gap charge certificate can spend the whole old diagonal

Fix the actual consecutive odd-prime half-gaps through **80,420,113** and append nine synthetic positive integer half-gaps. The [initial binary-charge certificate](https://github.com/eliottcassidy2000/math/blob/e3bc8bba96de0442c9245df652fa89053ed027a2/research/lagrange-gilbreath-nine-terminal-gaps-binary-charge-certificate.md) stopped the clock early at depth 148,213. With the whole old diagonal available, the same causal certificate proves:

* For every parity pattern, a common half-gap cap of **260,439** suffices. The worst schedule finishes at depth **4,692,503**, sixteen before the old boundary is exhausted. The full nine-input apex is exactly 1 XOR the nine input parities.
* If all nine half-gaps are even, the cap rises to **260,686**, with the schedule finishing at depth **4,692,514**.
* These integer caps are sharp **for this scheduling test with the common deadline 4,692,519**, not asserted sharp for the true nonlinear fibers. At universal cap+1 only one parity pattern on the first eight inputs fails the schedule: gaps 2,3,4,8 odd, the rest even (the ninth parity never controls its own cooling). It falls two charges short on the ninth site. At even cap+1 the all-even schedule falls six charges short.

This is a fixed-ancestry synthetic statement. Neither a shortage in the scheduler nor a successful schedule asserts primality of the new endpoints or determines the general Gilbreath conjecture.

## Why the deadline calculation is exact for the test

After an immediate predecessor becomes binary, each actual one consumes one unit of the next site's worst-case debt B−1. Starting that site's tariff earlier would use an integer value known only modulo 2 and is not justified. A prefix-rank lookup gives the first depth at which the required post-activation ones have been counted. Starting the next site later cannot improve its deadline: the available suffix of the charge history only shrinks. It follows by induction that the greedy completion depth, for each chosen parity pattern, is the earliest allowed by these rules. The cap feasibility test is monotone. Only the first eight parities affect the nine-site completion time.

The replay keeps the all-even binary state in one byte per time point and cumulative lane counts only at 128-step boundaries. A queried parity pattern adds a binomial-parity correction depending only on the low time bits. A rank lookup therefore reads a coarse prefix and fewer than 128 explicit observations, regardless of the depth. We use the same verified 174-step integer collar and the old Pascal diagonal as in the preceding research. The upper bounds and first failed caps are checked using exact integer counts.

```js
const got=(()=>{
const p0=80420117,D=174,M=p0,S=new Uint8Array((M>>1)+1);S[0]=1;
for(let p=3;p*p<=M;p+=2)if(!S[p>>1])
  for(let n=p*p;n<=M;n+=2*p)S[n>>1]=1;
let g=new Uint8Array(4800000),N=0,last=3;
for(let p=5;p<=M;p+=2)if(!S[p>>1]){
 let h=(p-last)/2;if(h>255)throw Error(h);g[N++]=h;last=p;
}
if(N!==4692520||last!==p0)throw Error("endpoint");

let L=[],E=[],q=N;
for(let d=0;d<D;d++){L.push(g[q-1]);E.push(g[q-2]);for(let i=0;i<q-1;i++)g[i]=Math.abs(g[i]-g[i+1]);q--;}
if(E.slice(16).some(x=>x>1)||L.slice(16).some(x=>x>1)||g.subarray(0,q).some(x=>x>1))throw Error("binary");
const a=g.slice(0,q);a.reverse();
const b=a.slice(1);
function xor(A){for(let k=1;k<A.length;k*=2)for(let j=k;j<A.length;j+=2*k)for(let i=j;i<Math.min(j+k,A.length);i++)A[i]^=A[i-k];}
xor(a);xor(b);

const R=N-1, C=16, W=128, stride=(R>>7)+1, period=16;
const A=new Uint16Array(R), EP=new Int32Array(R+1);
const bank=Array.from({length:8},()=>Array.from({length:period},()=>new Int32Array(stride)));
const freq=Array.from({length:8},()=>new Int32Array(period));
let v=0;
for(let t=0;t<R;t++){
 if(!(t&(W-1)))for(let j=0;j<8;j++)for(let r=0;r<period;r++)bank[j][r][t>>7]=freq[j][r];
 A[t]=v;
 for(let j=0;j<8;j++)freq[j][t&15]+=v>>j&1;
 const e=(t<D?E[t]:b[t-D])&1;EP[t+1]=EP[t]+e; v=((v^(v<<1))&255)^e;
}
const bits=Array.from({length:8},(_,j)=>Array.from({length:1<<(j+1)},(_,mask)=>{let v=0;for(let r=0;r<16;r++){let p=0;for(let i=0;i<=j;i++)if(((j-i)&r)===j-i)p^=(mask>>i)&1;v|=p<<r;}return v;}));
function count(j,s,t){if(j<0)return EP[t];const block=t>>7,start=block<<7;
 const Q=bank[j],F=bits[j][s&((2<<j)-1)];let n=0;
 for(let r=0;r<16;r++){const q=Q[r][block];n+=(F>>r&1)?(start>>4)-q:q;}
 for(let i=start;i<t;i++)n+=((A[i]>>j)^(F>>(i&15)))&1;
 return n;
}
function stop(B,s,trace=false){let t=C,T=[];
 for(let j=0;j<9;j++){
   const target=count(j-1,s,t)+B-1;
   if(count(j-1,s,R)<target)return trace?{j,t,missing:target-count(j-1,s,R),T}:false;
   let a=t,b=R;while(a<b){let q=(a+b)>>1;if(count(j-1,s,q)>=target)b=q;else a=q+1;}
   t=b;T.push(t);
 }
 return trace?T:true;
}
function firstBad(B){for(let s=0;s<256;s++)if(!stop(B,s))return s;return -1;}
function solve(f){let a=8192,b=Math.floor(R/8);if(f(b))throw Error("bound");while(a<b){const m=Math.ceil((a+b)/2);if(f(m))a=m;else b=m-1;}return a;}
const universal=solve(B=>firstBad(B)<0),even=solve(B=>stop(B,0));
let max=0,s0=0;for(let s=0;s<256;s++){const t=stop(universal,s,true).at(-1);if(t>max){max=t;s0=s;}}
let fail=[];for(let s=0;s<256;s++)if(!stop(universal+1,s))fail.push(s);
return {R,universal,even,max,s0,fail,details:[stop(universal,s0,true),stop(universal+1,fail[0],true),stop(even,0,true),stop(even+1,0,true)],check:[stop(8192,0,true),stop(8192,50,true)]};
})();
if(JSON.stringify(got)!=="{\"R\":4692519,\"universal\":260439,\"even\":260686,\"max\":4692503,\"s0\":142,\"fail\":[142],\"details\":[[521327,1042606,1564091,2085005,2607028,3127923,3648735,4170867,4692503],{\"j\":8,\"t\":4170879,\"missing\":2,\"T\":[521329,1042609,1564093,2085007,2607030,3127930,3648747,4170879]},[521797,1043562,1564314,2086336,2608191,3129009,3650272,4171625,4692514],{\"j\":8,\"t\":4171637,\"missing\":6,\"T\":[521798,1043563,1564318,2086341,2608205,3129018,3650284,4171637]}],\"check\":[[16498,32871,49210,65492,81925,98279,114841,131257,147721],[16498,32871,49298,65674,82253,98672,115340,131800,148213]]}")throw Error(JSON.stringify(got));
```
