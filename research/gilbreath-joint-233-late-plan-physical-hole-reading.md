# How many physical holes identify the final three prime choices?

Condition on one of the [49,344 optimal cap-233 twelve-mark CRT classes](https://github.com/eliottcassidy2000/math/blob/72641da12a2f26a186981d414de9387dccb7b1f5/research/gilbreath-shift-thirty-cap83-twelve-mark-233-exact-joint-census.md) on the leading cap-83 row. Reveal only membership queries about the full unresolved mask at 223 (half-offset addresses). The output is the actual triple of bucket choices for primes 227,229,233, not a reconstructed prefix or just an admissible alternative. Prime 233 is already forced, so the output is represented below by the two named outside addresses for 227 and 229.

* With perfect replies the exact budgets are **13 fixed reads, 12 adaptive**. Under the uniform distribution on the actual 49,344 classes, optimum expected adaptive cost is 222540/49344 ≈ **4.510**, starting at address **348**.
* With one located erased report and no rereading, the exact budgets are **16 fixed, 14 adaptive**.
* One unlocated wrong report is impossible even if all sites are read: the rows {105,120,338,347,348} and {105,120,288,338,347} prescribe different late plans and differ only at 288 and 348.

There are 21 full masks and 20 outputs. Reading old sites alone cannot always identify the output: the old mask {105,120,132} supports both 120,132 and 132,120. Address 347 distinguishes these two because the first full mask contains 347 and the second contains 359 instead.

## Census and proof

In the linked census replay, accumulate coverage before 223 on the full R instead of old, retaining the old-mask histogram by projection to addresses below 335. Tabulate the full residual mask and the two late addresses jointly at each leaf. The resulting table is embedded below. For fixed reads, a pair of rows prescribing different plans must differ on at least one retained query, or on two for one located erasure. For feedback, a coordinate constant on the surviving candidates is never needed. During perfect replies the only state is the set of surviving rows. With a located erasure, also track which now-unavailable coordinate was erased; every previously answered coordinate is already constant on the surviving rows. The recurrence checks all distinct first queries and a third branch only while the erasure remains available. This is a finite decision problem, not a promise about a new prefix outside the conditioned catalogue.

```js
const data=[[[105,120,338,347,348],"120,348",600],[[105,120,288,338,347],"120,288",4356],[[105,120,258,338,347],"120,258",3372],[[105,120,237,338,347],"120,237",3624],[[105,120,222,338,347],"120,222",2928],[[105,120,198,338,347],"120,198",5040],[[105,120,204,338,347],"120,204",4380],[[105,119,120,338,347,348],"120,348",14760],[[105,120,159,338,347],"120,159",1356],[[105,120,189,338,347],"120,189",1488],[[105,120,228,338,347],"120,228",852],[[15,105,120,338,347],"120,15",600],[[105,120,132,338,347],"120,132",1008],[[69,105,120,338,347],"120,69",1260],[[105,132,288,338,359],"132,288",600],[[105,132,258,338,359],"132,258",504],[[105,132,237,338,359],"132,237",504],[[105,132,222,338,359],"132,222",504],[[105,132,204,338,359],"132,204",600],[[105,120,132,338,359],"132,120",504],[[69,105,132,338,359],"132,69",504]]
const full=(1<<data.length)-1
const labels=[...new Set(data.flatMap(x=>x[0]))].sort((a,b)=>a-b)
const queries=labels.map(l=>[l,data.reduce((m,[s],i)=>m|(+s.includes(l)<<i),0)]).filter(x=>x[1]!==full)
const M=queries.map(x=>x[1]), bit=x=>x?1+bit(x&(x-1)):0
const pairs=[]
for(let i=0;i<data.length;i++)for(let j=0;j<i;j++)if(data[i][1]!==data[j][1])
 pairs.push(M.reduce((v,m,k)=>v|(((m>>i^m>>j)&1)<<k),0))
const fixed=[Infinity,Infinity]
for(let x=0;x<1<<M.length;x++)for(let t=1;t<=2;t++)
 if(bit(x)<fixed[t-1]&&pairs.every(p=>bit(x&p)>=t))fixed[t-1]=bit(x)
const memo=new Map()
function depth(U,e){
 let y=null;for(let i=0;i<data.length;i++)if(U>>i&1){
  if(y===null)y=data[i][1];else if(y!==data[i][1]){y=false;break}
 }
 if(y)return 0
 const k=U+((e+2)*2**data.length);if(memo.has(k))return memo.get(k)
 let ans=Infinity
 for(let i=0;i<M.length;i++)if(i!==e){
  const a=U&M[i],b=U&~M[i];if(!a||!b)continue
  ans=Math.min(ans,1+Math.max(depth(a,e),depth(b,e),e===-1?depth(U,i):0))
 }
 memo.set(k,ans);return ans
}
const meanMemo=new Map()
function cost(U){
 let y=null,n=0
 for(let i=0;i<data.length;i++)if(U>>i&1){
   n+=data[i][2];if(y===null)y=data[i][1];else if(y!==data[i][1])y=false
 }
 if(y)return [0,0]
 if(meanMemo.has(U))return meanMemo.get(U)
 let v=[Infinity,0]
 for(const [l,m] of queries){
  const a=U&m,b=U&~m;if(!a||!b)continue
  const h=n+cost(a)[0]+cost(b)[0];if(h<v[0])v=[h,l]
 }
 meanMemo.set(U,v);return v
}
if(String(fixed)!=="13,16"||depth(full,-2)!==12||depth(full,-1)!==14||
   String(cost(full))!=="222540,348"||Math.min(...pairs.map(bit))!==2)throw Error("read budget")
```

The physical query buys one named site flag, not a pooled parity or a simultaneous reading of a residue bucket. The catalogue comes from CRT divisor covers and does not certify any endpoint prime.
