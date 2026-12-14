# Four-paid Pascal report transport: a sharp frontier through 25 checks

In the calibrated 35-report chart at prime 84,047, use the [meet-closed bucket model and three-paid report bound](https://github.com/eliottcassidy2000/abstract-structures/blob/948a18c0669ebdecdb6a0a06a8f24dfc05c7f74c/abstract-concepts/pascal-report-distance-three-paid-exact-prefix-frontier.md). Already computed raw reports can be sent through separately failing XOR check channels. This does not model upstream missing prime labels or the raw-lane insurance bracket.

For **at least four** paid cells, enumerate the 7,176 bucket words of weight at most three. Their nearest wrong raw transcript has distance 2: its only paid buckets are 185,187,313, and it differs from the authentic transcript in precisely reports **40 and 248**. Hence r extra reports can never achieve distance greater than 2+r, even if they use unbounded fan-in. A 25-channel checked construction attains distance 27, using only single reports and pairwise XORs. By dropping arbitrary checks, any prefix or subcollection of size r attains 2+r for every 0≤r≤25. Thus the exact tolerated mixed budget is e+2f≤1+r for that entire range. In particular the target-four guarantee alone tolerates 26 erasures after 25 checks, unlike recovering all initial answers.

One such plan, with operations as multiset entries:

| Report carried | Copies |
|---|---:|
| 40 | 4 |
| 56 XOR 40 | 5 |
| 42 XOR 40 | 3 |
| 104 XOR 40 | 4 |
| 252 XOR 248 | 4 |
| 168 XOR 40 | 3 |
| 296 XOR 40 | 1 |
| 41 XOR 40 | 1 |

Repeated functions count only because their delivery channels fail independently. Bad words attain the reported distance in the bucket model: in each odd bucket use one output, in each even bucket use none. The nearest competitor gives the upper bound for any appended reports, and verification exhausts all other competitors; no full-code distance assumption is needed.

## The original chart's complete unprotected distance profile

Required paid count 1 has raw distance 8 (the all-even transcript). Required counts 2 and 3 have distance 6, by the exact search through two buckets. Required counts 4 through 19 have distance 2: the named three-bucket alternative lies at distance 2, and every one-report flip still has at least 19 odd buckets. Required counts 20 through 35 have distance 1, because some single flip leaves exactly 19. This quantifies the sudden jump from target 3 to target 4 and relates the transport bottleneck directly to the two fragile raw reports.

```js
const N=8192,L=512,h=N/L-1,p=[],s=new Uint8Array(110000);
for(let x=2;p.length<N+3;x++)if(!s[x]){p.push(x);for(let j=x*x;j<s.length;j+=x)s[j]=1;}
const lane=new Uint8Array(L);
for(let v=0;v<L;v++)for(let q=h;;q=(q-1)&h){lane[v]^=((p[N-q*L-v]-1)>>1)&1;if(!q)break;}
const Q=[40,56,104,120,168,184,248,41,57,185,249,42,58,106,122,170,186,250,187,251,252,253,254,255,296,312,504,313,505,506,507,508,509,510,511].sort((a,b)=>a-b);
const n=Q.length,sub=(a,b)=>(a&b)===a;
function solve(b){let z=[];for(let i=0;i<n;i++){let v=b[i];for(let j=0;j<i;j++)if(sub(Q[j],Q[i]))v^=z[j];z.push(v);}return z;}
if(solve(Q.map(q=>lane[q])).some(x=>x!==1)||p[N]!==84047)throw Error("marked fixture");

const w=x=>{let k=0;while(x){x&=x-1n;k++;}return k;};
const T=Q.reduce((a,u,i)=>a|(BigInt(lane[u])<<BigInt(i)),0n);
const Z=Q.map(v=>Q.reduce((a,u,i)=>a|(BigInt(sub(v,u))<<BigInt(i)),0n));
const c=(u)=>1n<<BigInt(Q.indexOf(u));
const checks=[[40],[40],[40],[56,40],[42,40],[56,40],[42,40],[104,40],[252,248],[56,40],[168,40],[104,40],[252,248],[42,40],[56,40],[296,40],[168,40],[104,40],[252,248],[56,40],[41,40],[168,40],[104,40],[252,248],[40]];
const D=checks.map(a=>a.reduce((z,u)=>z^(1n<<BigInt(Q.indexOf(u))),0n));
let by=[36,36,36,36],best=99,ways=0,close=[];
function walk(i,left,x){
 const b=w(x),j=3-left;by[j]=Math.min(by[j],b);
 if(b===2)close.push(Q.filter((_,j)=>x>>BigInt(j)&1n));
 best=Math.min(best,b+D.reduce((z,q)=>z+(w(x&q)&1),0));ways++;
 if(left)for(let j=i;j<n;j++)walk(j+1,left-1,x^Z[j]);
}
walk(0,3,T);
const one=Math.min(...Q.map((_,i)=>solve(Q.map((q,j)=>lane[q]^+(i===j))).reduce((a,b)=>a+b,0)));
if(by.join()!=="8,6,7,2"||best!==27||ways!==7176||JSON.stringify(close)!=="[[40,248]]"||one!==19)throw Error("census");
console.log({by,best,ways,close,one});
```

No optimality is claimed beyond 25 additional checks, for missing physical inputs, or for any noncalibrated prime prefix.
