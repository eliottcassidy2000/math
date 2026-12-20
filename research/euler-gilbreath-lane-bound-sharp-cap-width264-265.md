# Sharp cap boundaries for the uniform terminal lane schedule

At the frozen ancestry through 80,420,113, the [polynomial-size lane certificate](./shannon-gilbreath-264-terminal-gaps-polynomial-lane-certificate.md) treats the parity offsets in different time lanes as independent and charges cap minus one after each predecessor is binary. Applying exactly this schedule gives:

| Desired width | Largest cap certified | Cooling depth at that cap | Final-stage charges at next cap |
|---:|---:|---:|---:|
| 264 | 8,217 | 4,691,863 | 8,191 at cap 8,218 (needs 8,217) |
| 265 | 8,182 | 4,692,183 | 8,153 at cap 8,183 (needs 8,182) |

Thus 264 arbitrary positive synthetic appends are certified at a cap 25 above 8192; one extra append is certified with a sacrifice of ten from the original cap. For width 265 the normalized apex is 0 XOR the parity of the one-based appended indices 1–9, 218–233, and 250–265. The original prime-2 wall also extends by the [zero-read argument](./shannon-gilbreath-264-terminal-gaps-original-left-wall.md), because both cooling depths are earlier than the old apex.

These cap values are exact for **this lane relaxation and schedule**, not lower-bound obstructions against the actual nonlinear triangle. Monotonicity justifies testing neighboring caps: starting a charge interval later only removes available observations, and increasing the required charge cannot make that stage end sooner. So a larger cap has no earlier greedy completion at any stage.

## Replay
```js
const Z=80420113,N=4692519,B=8192;
const sieve=new Uint8Array((Z>>1)+1);sieve[0]=1;
for(let p=3;p*p<=Z;p+=2)if(!sieve[p>>1])for(let q=p*p;q<=Z;q+=2*p)sieve[q>>1]=1;
let g=new Uint8Array(N),n=0,last=3,M=0;
for(let p=5;p<=Z;p+=2)if(!sieve[p>>1]){let h=(p-last)/2;g[n++]=h&1;last=p;M=Math.max(M,h);}
if(n!==N||last!==Z||M!==110)throw Error("anchor");
let E=g.slice().reverse();
for(let k=1;k<n;k*=2)for(let j=k;j<n;j+=2*k)for(let i=j;i<Math.min(j+k,n);i++)E[i]^=E[i-k];

const caps=[8182,8183,8192,8217,8218],runs=caps.map(b=>({b,t:16,m:0,dead:false}));let a=E;
for(let j=0;j<265;j++){
 let R=j===0?1:1<<Math.ceil(Math.log2(j)),ones=new Uint32Array(R),zeros=new Uint32Array(R);
 let order=runs.filter(x=>!x.dead).sort((a,b)=>a.t-b.t);
 for(let r of order){let t=r.t,v=0;if(j===0){while(t<n&&v<r.b-1)v+=a[t++];}
 else {ones.fill(0);zeros.fill(0);for(;t<n&&v<r.b-1;t++){let c=t&(R-1);if(a[t]){if(ones[c]++<zeros[c])v++;}else if(zeros[c]++<ones[c])v++;}}
 if(v<r.b-1){r.dead=true;r.last=v;}else{r.t=t;r.m++;}}
 let next=new Uint8Array(n),x=0;for(let k=1;k<n;k++){x^=a[k-1];next[k]=x;}a=next;

}const [a0,a1,a2,a3,a4]=runs;
if(a0.m!==265||a0.t!==4692183||a1.m!==264||a1.last!==8153||
 a2.m!==264||a2.last!==5431||a3.m!==264||a3.t!==4691863||
 a4.m!==263||a4.last!==8191)throw Error("caps");
let d=N+265-1,b=0,mask=[];
for(let s=d;;s=(s-1)&d){if(s<n)b^=g[s];else mask.push(s-n+1);if(!s)break;}
if(b!==0)throw Error("apex parity");
console.log(runs,b,mask);
```
