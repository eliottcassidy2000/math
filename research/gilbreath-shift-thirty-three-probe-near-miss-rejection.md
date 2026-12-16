# Three early probes reject all catalogued shift-30 near misses

The [exact eleven-start census](https://github.com/eliottcassidy2000/math/blob/89f419a0c882e5d4caf69bb517000101aef7e62f/research/gilbreath-shift-thirty-exact-eleven-twelve-endpoint-scan-300-billion.md) has at least one extra prime at each of its eleven starts. For these rows it is enough to test three shared *physical offsets*. This remains true if we include the [large-start near miss](https://github.com/eliottcassidy2000/math/blob/d9f493ffd772844508da59989bfe779d84e96d95/research/gilbreath-shift-thirty-partial-wheel-first-eleven-screen.md) as a twelfth, **using only its ten reported probable-prime positions as the recorded mask**, not silently certifying them.

For the twelve rows there are exactly two minimum three-probe menus: {138,340,648} and {324,378,648}. The optimal orders under the uniform distribution on these twelve rows are respectively (340,648,138) and (324,648,378). Both stop on five rows after one probe and four more after two, so the mean is 11/6. With one located erasure or one false-negative report (and no false positives), six distinct probes are necessary and sufficient, e.g. {4,184,190,324,388,648}. The eleven certified rows alone also have sharp budgets three and six.

These are finite, retrospective rejection screens. An actual extra prime rejects a candidate; **passing the menu never certifies consecutiveness**. Probable-prime hits on the high row are a screening signal until verified. The contrast with the [targeted divisor wheel](https://github.com/eliottcassidy2000/math/blob/ffdc7594b688ac633a3beb0f12430f7463e30a4c/research/gilbreath-shift-thirty-near-miss-targeted-cover-frontier.md) is that the latter changes residues to force named positions composite on a fresh progression, while this bank tests an already given candidate without changing it.

## Exact replay

Each physical offset has one row mask. Rejecting every row requires one hit per row, or two if a hit can disappear. In a target-t multicover keep at most t copies of any mask. A strict submask with t surviving dominators is unnecessary: either a selected copy can move to an unselected dominator, or all t dominators already supply its entire coverage. Delete submasks in order of increasing cardinality, which justifies the simultaneous filter below. The search branches on an unmet row and every unused contact that can still supply it. Each test reduces total deficit by at most the largest available mask restricted to unmet rows.

```js
const starts=[476684419,2076675049,12358070173,13768675369,34457342473,36045725983,
 80826121279,136206964909,152444302333,237069151873,282895404079]
const E=[0,60,124,198,274,334,430,490,550,610,670]
const H=[64,190,322,382,472,484,570,588,624,648]
const P=[],f=new Uint8Array(532000)
for(let p=2;p<f.length;p++)if(!f[p]){P.push(p);for(let j=p*p;j<f.length;j+=p)f[j]=1}
function ip(n){for(const p of P){if(p*p>n)return true;if(n%p===0)return false}throw Error("bound")}
const I=Array.from({length:334},(_,i)=>2*(i+1)).filter(i=>!E.includes(i))
const M=I.map(o=>starts.reduce((m,s,i)=>m|(+ip(s+o)<<i),0))
function stock(high){return I.map((o,i)=>[o,M[i]|(high&&H.includes(o)?1<<11:0)]).filter(x=>x[1])}
const bit=x=>x?1+bit(x&(x-1)):0
function solve(high,t){
 const rows=starts.length+high,full=(1<<rows)-1,A=stock(high);let B=[]
 for(const [o,m] of A)if(B.filter(x=>x[1]===m).length<t)B.push([o,m])
 B=B.filter(([o,m])=>B.filter(([p,n])=>m!==n&&(m&n)===m).length<t)
 const by=Array.from({length:rows},(_,i)=>B.filter(([,m])=>m>>i&1))
 function dfs(m1,m2,limit,used){
  const need=t===1?m1:m2
  if(need===full)return used
  if(!limit)return null
  let max=0;for(const [o,z] of B)if(!used.includes(o))max=Math.max(max,bit(z&~need))
  if(Math.ceil((bit(full^m1)+(t===2?bit(full^m2):0))/max)>limit)return null
  let list
  for(let i=0;i<rows;i++)if(!(need>>i&1)){
    const a=by[i].filter(([o])=>!used.includes(o))
    if(!list||a.length<list.length)list=a
  }
  for(const [o,z] of list){
    const y=dfs(m1|z,m2|(m1&z),limit-1,[...used,o]);if(y)return y
  }
  return null
 }
 for(let d=1;d<=6;d++){const y=dfs(0,0,d,[]);if(y)return y}
 throw Error("cover")
}
for(const high of [0,1])for(const t of [1,2])if(solve(high,t).length!==3*t)throw Error("optimum")
const A=stock(1),F=4095;let count=0,best=Infinity,orders=[]
for(const [a,x] of A)for(const [b,y] of A)if(a!==b)
 for(const [c,z] of A)if(c!==a&&c!==b&&(x|y|z)===F){
   count++; const s=36-bit(x)-bit(x|y)
   if(s<best){best=s;orders=[]}
   if(s===best)orders.push([a,b,c])
 }
if(count!==12||best!==22||orders.length!==2)throw Error("menus")
```
