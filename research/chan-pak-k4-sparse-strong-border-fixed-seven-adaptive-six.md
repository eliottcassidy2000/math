# K4 sparse strong-border query budget: seven fixed, six adaptive

In [Euler's six-read adaptive bank](euler-k4-strong-border-six-adaptive-reads.md), the first five fixed measurements leave exactly two cores per transcript, and an adaptive sixth resolves them. We now show that **no six fixed probes from the entire 193-mask sparse border bank can recover all 64 labeled cores**. Seven fixed probes suffice, so the adaptive advantage is exactly one bit for this bank, not just a failure of the particular earlier five.

## Exact fixed-six exclusion

Recovery by six binary measurements of 64 inputs is bijective onto all six-bit outputs. Consequently every selected measurement must be balanced on the whole set, every pair must be balanced on every first-measurement fibre, and every next measurement must bisect all earlier fibres. This condition is necessary and sufficient. It supports an exact monotone backtracking search without enumerating 193 choose 6 full sets.

Represent a measurement by its 64-bit truth table. Deduplicate equal and complementary truth tables, since either produces exactly the same splits. The bank of193 cross masks gives 62 balanced columns up to complement. At each step retain only later candidates bisecting every current fibre. The number of visited feasible ordered-prefix nodes at depths0,…,6 is 
```
1, 62, 829, 1272, 113, 7, 0
```
No depth-six node exists. The entire bank, not only Euler's chosen five, is therefore excluded at six fixed reads.

## Seven-read witness

The fixed masks (encoding as in Euler's note) are
```
3139, 899, 3083, 563, 395, 2240, 3073
```
The first five split the 64 cores into32 equal fibres. The two final fixed masks together separate every pair, giving 64 distinct seven-bit transcripts. This can be viewed as a two-colour covering of the final ambiguity matching. The earlier initial five admit no pair of fixed final probes (all 193 choose2 checked); changing the first-five frame is decisive.

## Replay

Compute A, the map from sparse cross mask to the 64-bit response word, exactly as in the [previous note](euler-k4-strong-border-six-adaptive-reads.md). Its bank is the union of subgraphs of the stated marked alternating paths. The strong wrapper preserves the response bit and adds two vertices (host order9); all seven probes obey the same physical restrictions.

```js
const all=(1n<<64n)-1n;
function pc(x){let k=0;while(x){x&=x-1n;k++}return k}
let uniq=new Map();
for(let [q,b0] of A){
 if(pc(b0)!==32)continue;
 let b=(b0&1n)?all^b0:b0;
 if(!uniq.has(b))uniq.set(b,q);
}
let C=[...uniq].map(([b,q])=>({b,q})),nodes=Array(7).fill(0);
function visit(cs,parts,depth){
 nodes[depth]++;
 if(depth===6)return;
 const half=32>>depth;
 for(let i=0;i<cs.length;i++){
  let c=cs[i],nextParts=[];
  for(let p of parts){
   let x=p&c.b;
   if(pc(x)!==half)break;
   nextParts.push(x,p^x);
  }
  if(nextParts.length!==2*parts.length)continue;
  let next=cs.slice(i+1).filter(v=>nextParts.every(p=>pc(p&v.b)===(half>>1)));
  visit(next,nextParts,depth+1);
 }
}
visit(C,[all],0);
if(A.size!==193||uniq.size!==62||nodes[6]!==0)throw Error("fixed six");
const Q=[3139,899,3083,563,395,2240,3073],outputs=new Set();
for(let i=0;i<64;i++)outputs.add(Q.reduce((s,q,j)=>s+(Number(A.get(q)>>BigInt(i)&1n)<<j),0));
if(outputs.size!==64)throw Error("fixed seven");
```

The minimal resource depends on the allowed view: square-to-tournament dimensions give six information bits, six adaptive physical reads realize that minimum, but seven fixed physical reads are forced. This is exactly the old 64-tiling/6-context problem re-expressed in a real strong-tournament Hamiltonian probe. It also joins the adaptive three-bit Rule30 resolution and the marked Witt missing-direction principle: the final bit is present, but the correct *view* depends on earlier observations. The result applies to the specified sparse bank, not arbitrary border orientations or the Chan–Pak spectrum.
