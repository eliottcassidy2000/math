# Three shores: active 11 retains width 64, active 13 cuts it to 54

The [three-active-prime literal cap](https://github.com/eliottcassidy2000/math/blob/d77080ae4378a206db0332c57b1ca4a974307147/research/hadamard-gilbreath-three-shore-wheel-crt-permutation-cap.md) extends to all active odd primes through 17. Consider increasing half-offsets s i+a_i, a_i∈{0,1,2}, s≥3. Keep the third row literally in {0,1}, not all zero. Mark the starting wheel address r by requiring s(i+r)+a_i nonzero at every active prime. Since s is a unit on the wheel, this is equivalent to allowing any odd starting phase in the raw prime formulas.

| Active primes through | Modulus | Maximum width | Number of maximizing (s mod M,r mod M) pairs |
|---:|---:|---:|---:|
| 7 | 105 | 64 | inherited cap |
| 11 | 1155 | 64 | 2 |
| 13 | 15015 | 54 | 4 |
| 17 | 255255 | 54 | 4 |

All maximizing slopes still reduce to ±34 modulo 105. For active primes through 17 an explicit maximizing pair is s=44974 and r=74227. A label tape is
```
022121101001122121101022001022002121101001122121101002
```
Here the two slopes are ±44974 mod 255255. The bound is unconditional for consecutive-prime tapes above the wheel primes whose drift is active at each tested prime. Attainment is shown in the wheel language; Dickson would give exact prime attainment by choosing the indicated slope class, making the slope divisible by the remaining primes up to the width, and assigning a fresh CRT guard to each skipped odd offset.

## Proof and replay

Each successive active prime filters the prior wheel without changing the local height recurrence. At any tested width, keep every base pair that supports a literal nonzero binary row. Lift both coordinates modulo the next prime, and apply the recurrence with the enlarged wheel. This filter is complete because restricting a qualifying tape to a smaller wheel leaves its height pattern unchanged. To exclude larger widths from a failed test at width L≥4, trim any putative larger tape to L sites containing a nonzero third-row entry. The recurrence stores the last three labels and whether the word has emitted a 1; the appended local value is the difference of the two successive absolute curvatures, in magnitude.

```js
const run=(maxExtra=3)=>{
const gcd=(a,b)=>b?gcd(b,a%b):a, P=[3,5,7,11,13,17];
const rows=[...Array(54)].map((_,k)=>[0,1,2].map(d=>{const a=(k%27/9)|0,b=(k%9/3)|0,c=k%3,z=Math.abs(Math.abs(d-2*c+b)-Math.abs(c-2*b+a));return z>1?-1:(k>=27||z===1?27:0)+3*(k%9)+d;}));
function walk(s,r,M,L,want=false){
 let map=new Map([[0,""]]);let ps=P.filter(p=>M%p===0);
 for(let i=0;i<L;i++){let nxt=new Map(),v=(s*(i+r))%M;for(let d=0;d<3;d++)if(ps.every(p=>(v+d)%p))for(let [k,w] of map){let q=i<3?3*(k%9)+d:rows[k][d];if(q>=0&&!nxt.has(q))nxt.set(q,want?w+d:"");}if(!nxt.size)return null;map=nxt;}
 for(let [k,w] of map)if(k>=27)return w;
 return null;
}
const result={};
for(let extra=1;extra<=maxExtra;extra++){
 const M=[105,1155,15015,255255][extra],m0=[105,105,1155,15015][extra];
 for(let L=extra===1?64:result[extra-1].L;L>=4;L--){
  let hits=[],bt=[];
  let pre=[]; for(let s=1;s<105;s++)if(gcd(s,105)===1)for(let r=0;r<105;r++)if(walk(s,r,105,L)!==null)pre.push([s,r]); for(let m=105;m<m0;){const next=m*(m===105?11:13), tmp=[];for(let [s,r] of pre)for(let t=s;t<next;t+=m)if(gcd(t,next)===1)for(let u=r;u<next;u+=m)if(walk(t,u,next,L)!==null)tmp.push([t,u]);pre=tmp;m=next;}bt=pre;
  for(let [s,r] of bt)for(let t=s;t<M;t+=m0)if(gcd(t,M)===1)for(let u=r;u<M;u+=m0)if(walk(t,u,M,L)!==null)hits.push([t,u]);
  if(hits.length){const [s,r]=hits.reduce((a,b)=>a[0]<b[0]||a[0]===b[0]&&a[1]<b[1]?a:b);result[extra]={M,L,count:hits.length,base:[...new Set(hits.map(x=>x[0]%105))].sort((a,b)=>a-b),hits,example:{s,r,a:walk(s,r,M,L,true)}};break;}
 }
}
return result;
};
const ans=run();
if(Object.values(ans).map(o=>o.L+":"+o.count).join()!=="64:2,54:4,54:4") throw Error("caps");
for(const {M,L,example:{s,r,a}} of Object.values(ans)){
 if(a.length!==L)throw Error("width");
 const b=Array.from(a,Number);
 if(b.some((v,i)=>(s*(r+i)+v)%M===0||
  [3,5,7,11,13,17].some(p=>M%p===0&&(s*(r+i)+v)%p===0)))throw Error("wheel");
 let y=b.map((v,i)=>s*i+v);
 for(let d=0;d<3;d++)y=y.slice(1).map((x,i)=>Math.abs(x-y[i]));
 if(!y.includes(1)||y.some(t=>t>1))throw Error("literal row");
}
```

This does not constrain the leading wall at prime 2, or assert all active-prime charts come from consecutive primes.
