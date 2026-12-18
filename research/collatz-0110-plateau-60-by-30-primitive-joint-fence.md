# The 6.93m plateau through 60 binary digits and 30 primitive reverse steps

Combine the [60-bit forward bank](https://github.com/eliottcassidy2000/math/blob/acc9367a49ea899d456f87b8f1d2420fad6bfb88/research/collatz-0110-60-bit-26-step-crt-minimum-sorted-search.md) with [Riemann's primitive backward compiler](https://github.com/eliottcassidy2000/math/blob/b2baa125dd42371cabc338eb5d8ec5473478fb2a/research/riemann-collatz-0110-height-693-joint-depth27.md), deepened to 30 odd steps per probe. In the least-gap 0110 target-adjacency chart (m=25339+24576t; p=2m−5461), and conditional on the cycle staying below 6.93m, the first parameter not excluded is now
```
t = 3943037742174075513856
m = 96904095551670079828550395 .
```
This is first both with and without the separate m>=2^64 input; we use the earlier independent exclusion for t<2^24. Neither address is a cycle witness.

The forward bank has 173,569 residues mod 2^60. The reverse bank has 321,554 residues mod 3^30, requiring even the **last** two predecessor sites to be units mod 3. The circular CRT search finds the first representative without expanding 55,811,806,226 joint classes; their density in the exact common period is less than 2.352·10^(-22). The exact first index of the winning binary cylinder is 46196418658855936, and adding 3420 copies of 2^60 gives the minimum above. A check modulo 144 or 1440 is a much coarser projection, and every additional mod-5 lift remains available because the two propagated banks have only 2 and 3 in their period.

At the minimum the actual backwards words are:
```
from m: 223211113211121321113121132211
from p: 213122121212211113121212213111
```
Each resulting site is odd, a unit mod 3 and lies inside the claimed width. The corresponding literal forward paths remain inside the required windows for the binary test. Thus this is an exact finite cutoff, not just a union bound.

## Replay

Take `exact` and `reverse` from Riemann's pinned note, stopping at `const A=exact`. Append:
```js
function inv(a,b){let c=1n,d=0n,m=b;while(b){const q=a/b;[a,b]=[b,a-q*b];[c,d]=[d,c-q*d];}return(c%m+m)%m;}
function lb(a,x){let l=0,r=a.length;while(l<r){let m=(l+r)>>1;if(a[m]<x)l=m+1;else r=m;}return l;}
const T=((1n<<64n)-25339n+24575n)/24576n;
function combine(ff,rr,p2,p3,T){
 const D=p2/8n,I=inv(D,p3),Q=rr.map(x=>x*I%p3).sort((a,b)=>a<b?-1:a>b?1:0);
 let best=null,win=null;
 for(const f of ff){const shift=(f/8n)*I%p3,K=T>f?(T-f+p2-1n)/p2:0n,key=(shift+K)%p3,j=lb(Q,key),near=Q[j]??Q[0],k=K+(near-key+p3)%p3,t=f+p2*k;
 if(best===null||best>t){best=t;win=[f,k,(t/8n)%p3].map(String);}}
 return [String(best),win];
}

const F=exact(60,693n,100n,1n<<24n,20_000_000), B=reverse(30,693n,100n,1_400_000);
const P=1n<<60n,Q=3n**30n;
if(F.exceed||F.leaves.length!==173569||F.leaves.some(x=>x[2]!=="0"||x[3]!==null||BigInt(x[0])%8n)||
 B.amb||B.ans.length!==30||B.R.length!==321554)throw Error("banks");
const four=Array.from(new Set(B.R.map(x=>String(x[4]*inv(8n,Q)%Q)))).map(BigInt);
if(four.length!==321554)throw Error("duplicates");
const ff=F.leaves.map(x=>BigInt(x[0])), ans=combine(ff,four,P,Q,T), raw=combine(ff,four,P,Q,1n<<24n);
if(String(ans)!=="3943037742174075513856,46196418658855936,3420,25017360617867"||String(raw)!==String(ans))throw Error(ans);
const t=BigInt(ans[0]),m=25339n+24576n*t,p=2n*m-5461n;
for(const [s,w] of [[m,"223211113211121321113121132211"],[p,"213122121212211113121212213111"]]){
 let x=s;for(const a of w){const v=(x<<BigInt(a))-1n;if(v%3n)throw Error("word");x=v/3n;if(!(x%2n)||x%3n===0n||x<m||100n*x>=693n*m)throw Error("inverse");}
}
for(const [s,n] of [[m,72],[p,73]]){let x=s;for(let i=0;i<=n;i++){if(x<m||(x&1n)&&100n*x>=693n*m)throw Error("forward");x=x&1n?(3n*x+1n)/2n:x/2n;}}
```

This uses both phase banks on one integer address, not independent probabilities. The next genuine strengthening would put a compatibility condition on a shared site, rather than adding an unconstrained mod-5 digit.
