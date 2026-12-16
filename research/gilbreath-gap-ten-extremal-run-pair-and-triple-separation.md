# Exact wheel separation of two and three cap-ten extremal prime runs

This extends the [six 75-label gap-ten extremizers and their replay](https://github.com/eliottcassidy2000/math/blob/8af715fc84b770d9d6c381744ec6458fc7ee5b87/research/gilbreath-gap-ten-seventy-five-and-three-deletions.md), by transferring [difference wheels](https://github.com/eliottcassidy2000/abstract-structures/blob/47eb001af50e649157aca174dbfcc2ba8e1b3538/abstract-concepts/difference-wheels-for-coupled-periodic-runs.md) from *centers* to *physical starts*. It complements the [first-start exclusion](https://github.com/eliottcassidy2000/math/blob/f48c2ab3d747190bcbdec517f70320d39aec9480/research/gilbreath-gap-ten-75-prime-runs-crt-guard-and-10e27-exclusion.md); placement and spacing are distinct.

* Two actual 75-prime runs with all full gaps at most ten have starts at least **1,417,713,998,805,874** apart.
* For any three such runs the span of the three starts is at least **117,464,067,298,848,270**. A wheel extremizer has middle start displaced by **116,046,353,300,042,396** from the first. The triple bound is larger than eighty times the pair spacing; the pair-optimal step cannot be iterated.
* Both numbers are exact for wheel admissibility and would be exact for actual runs under Dickson. There is no assertion that either type of prime run has been found.

## Why the exact test is finite

Let V_i, i=0,...,5, be the offset sets in the upstream replay order. Each template has a single allowed start at every prime through 41. The CRT representatives a_i in this order, modulo Q=41#=304250263527210, are

    145983983852867  88623683675687 112089261020897
    192161002505863 215626579851073 158266279673893.

They already imply any actual start above 41 is above 223. The small-prime exception cannot yield 75 labels, since a gap 14 follows the initial run ending at 113. Multiply-marked placement with labels V_i and displacements d_1=0<d_2<... uses the candidate union U=∪_j(d_j+V_i_j). At p≤41 the exact compatibility is d_j ≡ a_i_j−a_i_1 mod Q; at larger p, test if U misses a residue. Unlike the one-template test, p larger than 75 can still block. With k templates, p>75k is vacuous. No probabilistic independence assumption enters.

Every positive pair distance is a member of one of 36 arithmetic lists. Enumerate them merged in increasing order and retain the ones passing the two-mask union test. For three starts, if i labels the first, j the last and h the middle, a span D requires a middle e in the ij test's triangle: the retained pair i→h has length e, h→j has length D−e, and the three-mask union must still pass. This algorithm is complete because both shorter pair distances have already been processed. At the first triple, (i,h,j)=(1,4,2) in the replay order. CRT glues missing-residue choices for the entire union, using one translate rather than independent starts. The realizations are disjoint because their start differences exceed 450. Each surviving union, as a fixed finite admissible tuple, would give simultaneous primes under Dickson; skipped sites can be guarded by separate CRT primes if needed.

## Replay extension (JavaScript)

Append this to the linked six-template replay after its assertions, where V contains the six lists in its generated order. Residue sets are represented as prime-length binary masks.

```js
const primes=Array.from({length:224},(_,i)=>i+2)
 .filter(n=>{ for(let d=2;d*d<=n;d++)if(n%d===0)return false; return true; });
const lo=primes.filter(p=>p<=41), hi=primes.filter(p=>p>41&&p<=225);
function addr(v) {
 let a=0n,m=1n;
 for(const p of lo){
   const good=Array.from({length:p},(_,r)=>r)
     .filter(r=>v.every(x=>(x+r)%p!==0));
   assert(good.length===1);
   while(a%BigInt(p)!==BigInt(good[0]))a+=m;
   m*=BigInt(p);
 }
 return [a,m];
}
const addresses=V.map(v=>addr(v)[0]), Q=addr(V[0])[1];
assert(Q===304250263527210n);
const lists=[];
for(let i=0;i<6;i++)for(let j=0;j<6;j++)
 lists.push([(addresses[j]-addresses[i]+Q)%Q || Q,i,j]);
lists.sort((a,b)=>a[0]<b[0]?-1:a[0]>b[0]?1:0);
const mask=V.map(v=>hi.map(p=>v.reduce((b,x)=>b|(1n<<BigInt(x%p)),0n)));
const full=hi.map(p=>(1n<<BigInt(p))-1n);
function rotate(b,s,t){
 const p=BigInt(hi[t]); s%=p;
 return ((b<<s)|(b>>(p-s)))&full[t];
}
function passes(i,j,d,h=-1,e=0n){
 return hi.every((p,t)=> (h<0&&p>150) ||
   (mask[i][t]|rotate(mask[j][t],d,t)|
    (h<0?0n:rotate(mask[h][t],e,t)))!==full[t]);
}
const seen=V.map(()=>V.map(()=>[]));
let pair=null, triple=null;
outer:for(let k=0n;k<=386n;k++)for(const [d,i,j] of lists){
 const D=d+k*Q;
 if(!passes(i,j,D))continue;
 pair??=D;
 seen[i][j].push(D);
 for(let h=0;h<6;h++){
   const tails=new Set(seen[h][j]);
   for(const e of seen[i][h]){
     if(e>=D)break;
     if(tails.has(D-e)&&passes(i,j,D,h,e)){
       triple=[D,e];break outer;
     }
   }
 }
}
assert(pair===1417713998805874n);
assert(triple.join()=== '117464067298848270,116046353300042396');
```
