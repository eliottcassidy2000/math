# Gate obstruction on actual odd-prime half-gap panels through two million

**Endpoint correction:** the earlier tally of 13 referred to the odd height before the final ordinary step. Five are paired with a surviving even bit of one, leaving [eight actual hot apices](https://github.com/eliottcassidy2000/math/blob/4d18a0bb1a898b31dbd9b23308ce104c9d978ee7/research/fermat-gilbreath-prime-gate-parity-sets-and-three-named-reads.md). The filter counts are unchanged.

This is an exact finite census, not a proof of the prime-2 leading wall or a probabilistic model. The [shared-path criterion](https://github.com/eliottcassidy2000/math/blob/30bde7b662ea48e2a82f22d33428e51f5e8d832f/research/euclid-gilbreath-multiple-gate-nesting-and-sharp-polynomial.md) is used as a test, not assumed sufficient. The starting point is [Littlewood's prime-derived binary lane](https://github.com/eliottcassidy2000/math/blob/main/research/littlewood-gilbreath-depth122-binary-lane-exact-xor-and-gated-odd-lane.md).

Take all consecutive odd primes through 2,000,000 and their half-gaps. For initial fold depths 10,30,60,100,122,150, test each length 2T+2 window of the folded row, at T=6,10,16. Count a window only if all even-indexed positions are 0/1 and its odd-indexed maximum is 2 or 3. Compute both the minimum gate charge on a predecessor path and the actual next 2T+1 absolute-difference steps. A window passes the gate test if its minimum charge is at most its odd-lane maximum minus 2.

| Double depth T | Eligible windows | Gate test passes | Actual apex >1 |
|---:|---:|---:|---:|
| 6 | 15,881 | 1,436 | 8 |
| 10 | 12,166 | 190 | 0 |
| 16 | 9,424 | 7 | 0 |

The filter certifies 98.44% and 99.93% respectively of the eligible cold apices at T=10 and 16 without reading their individual odd heights beyond a cap. No actual hot apex fails the necessary test. All eight hot cases are cap three at T=6.

The gate and actual height lanes both matter. For example the prime window [227053,227363] at fold depth 10 has row `0,1,1,0,0,0,0,0,0,0,0,0,0,3`, minimum charge 1, actual apex 2. The prime window [609743,610439] at fold depth 30 has `0,0,0,1,0,0,0,1,0,2,0,3,0,0`, minimum charge 0, actual apex 2. The first of these rows contains a real binary-tail boundary spike when reversed; the second contains two nonbinary positions. There are also many zero- or one-charge false alarms, including every pass at T≥10 in this census. Windows in different rows or at different horizons may overlap; these are counts, not iid trials or estimates of a population rate.

## Exact replay

```js
const scan = (limit=1000000,depths=[10,30,60,100,122,150],Ts=[6,10,16])=>{let a=new Uint8Array(limit+1);for(let p=2;p*p<=limit;p++)if(!a[p])for(let j=p*p;j<=limit;j+=p)a[j]=1;
let primes=[3]; let p0=3,d=new Uint32Array(Math.max(...depths)+1),idx=-1,B=2*(Math.max(...Ts)+1),hist=depths.map(()=>new Uint16Array(B)),stat={};
for(let p=5;p<=limit;p+=2)if(!a[p]){let v=(p-p0)/2;p0=p;idx++;primes.push(p);for(let i=0,m=Math.min(idx,d.length-1);i<=m;i++){let c=d[i];d[i]=v;v=Math.abs(v-c);}
for(let s=0;s<depths.length;s++){let j=depths[s],buf=hist[s];buf[idx%B]=d[j];for(let T of Ts){let i0=idx-2*T-1;if(i0<j)continue;let h=[],b=[],m=1,ok=true;for(let i=0;i<=T;i++){let w=buf[(i0+2*i)%B];if(w>1){ok=false;break;}b.push(w);let z=buf[(i0+2*i+1)%B];if(z>3){ok=false;break;}h.push(z);m=Math.max(m,z);}
if(!ok||m<2)continue;let z=stat[j+","+T+","+m]??={count:0,can:0,hot:0,miss:0};z.count++;let g=b.slice(1),cost=Array(T+1).fill(0);
for(let n=T;n>=1;n--){for(let i=0;i<n;i++){cost[i]=Math.min(cost[i],cost[i+1])+g[i];g[i]^=g[i+1];h[i]=Math.abs(Math.abs(h[i]-b[i+1])-Math.abs(h[i+1]-b[i+1]));b[i]^=b[i+1];}}
let hot=Math.abs(h[0]-b[0])>1,pass=cost[0]<=m-2;z.can+=pass;z.hot+=hot;z.miss+=hot&&!pass;if(hot&&!z.hotExample){let start=idx-2*T-1-j;const pp=primes.slice(start,idx+2);let x=pp.slice(1).map((r,i)=>(r-pp[i])/2);for(let t=0;t<j;t++)x=x.slice(1).map((r,i)=>Math.abs(r-x[i]));const row=x.slice();for(let t=0;t<2*T+1;t++)x=x.slice(1).map((r,i)=>Math.abs(r-x[i]));if(x[0]!==Math.abs(h[0]-b[0]))throw Error('mismatch');z.hotExample={p,start:pp[0],row,height:x[0],cost:cost[0]};}if(hot!==pass&&!z.first)z.first={p,cost:cost[0],h:h[0]};}}}return stat;};
const result=scan(2000000);
for(const T of [6,10,16]) {
  const keys=["count","can","hot","miss"];
  const sum=Object.entries(result).filter(([k])=>+k.split(",")[1]===T)
     .reduce((a,[k,v])=>a.map((x,i)=>x+v[keys[i]]),[0,0,0,0]);
  console.log(T, sum);
}
```

The replay also reconstructs each bucket's first positive case from the actual consecutive prime subsequence, independently applying the ordinary absolute-difference triangle. One open step for the wall problem is to certify enough coarsely known lanes and then distinguish the remaining gate false alarms by carrying odd-height information. There is no infinite coverage claim.
