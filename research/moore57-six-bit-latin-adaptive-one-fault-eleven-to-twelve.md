# With one wrong Latin carry, the adaptive optimum is 12

In the full twelve-packet Latin carrier with named bundle owners, the six unknown orientation bits come in **three groups of two**. A named carry query tests a conjunction of two specified literals from distinct groups. This is the [six-bit local read](https://github.com/eliottcassidy2000/math/blob/d7d07d8e803054d0be5823cb5ba380b471ec0666/research/moore57-six-by-twelve-latin-carry-exact-seven-four-reads.md), with the [18-read optimal fixed one-error bank](https://github.com/eliottcassidy2000/math/blob/6995e5492b8e0d81464ffa74cdb2039b9d9800e5/research/moore57-latin-carry-one-fault-sharp-eighteen.md). With adaptive questions and at most one wrong answer, an explicit strategy takes twelve, and an exhaustive decision-tree replay excludes eleven. Thus the optimum is **12**. The fault is a wrong reported carry, not a physical graph edit.

## A 12-read strategy

1. Pick x and y from different groups. Ask all four assignments of this pair as carry queries. Exactly one true answer is one. If there is exactly one reported one, no lie occurred among these four (a single flip changes the count), so x and y are known and the lie remains available. If there are two reported ones, the lie is spent and one additional query distinguishes their two assignments. If there are none, the lie is spent and at most three further pair queries identify the assignment. These cases exhaust all possibilities.
2. Once x and y are known, any single remaining unknown bit can be queried with a known true literal from a different group. If the lie was spent in step 1, read the four remaining bits directly and finish in at most eleven queries total.
3. Otherwise read the four bits directly (four queries). Pair the remaining bits across groups: one unidentified group-1 bit with one group-3 bit, and the unidentified group-2 bit with the other group-3 bit. For each pair query the conjunction of its two reported values (two checks). If both checks return one all four proposed bits are correct: a wrong proposed bit and a spuriously successful check would require two lies. If a check fails, the lie has been spent, either on one of that pair's two direct reads or on the check itself. Reread the two individual bits in that pair; the other pair is correct. Thus at most 4+4+2+2=12 reads.

## Ten reads cannot suffice

An adversary starts with two zero replies. Each query along that prefix is true on at most 16 of the 64 assignments, so at least 32 inputs are consistent with both answers with no lie. If only eight questions remain, each such input accounts for at least nine distinct future answer strings: the fully truthful path and the paths obtained by making exactly one answer wrong at each of the eight depths, then answering truthfully along that new branch. Those strings are distinct by their first departure from the truthful path. Any early-stopping strategy can be padded by dummy questions. For correct identification the strings for different inputs must be disjoint. Since 32·9=288>256, ten queries are impossible. The replay below settles the remaining depth.

As in the [moving-grid fault comparison](https://github.com/eliottcassidy2000/math/blob/d97cf7c8e0b52082e6dfc7922938cd7ac6932031/research/moore57-support90-noisy-grid-and-margin-joint-decoder.md), it matters that the data being verified are named, but the allowed faults here change answers directly, not adjacency.

## Exact depth-eleven exclusion

The analytic bounds leave one step. A finite decision-tree replay closes it: **eleven also fails**, so the adaptive optimum is **twelve**. The state (A,B) consists of candidates that have used zero or one lies, respectively. On a query mask Q and a yes answer the two new sets are `A∩Q` and `(B∩Q)∪(A\Q)`; interchange Q and its complement for no. At depth d remaining, the necessary volume bound is `(d+1)|A|+|B|≤2^d`. After that prune, try all 48 allowed carry masks, identifying queries equivalent up to swapping their two children on the surviving sets. Memoization is exact since (A,B,d) determines every continuation. The following no-dependency replay visits 11,181 nontrivial states and returns false at depth eleven. The bound is finite enumeration of the local read model, not an analytic nonexistence proof for the Moore graph.

```js
const pc = new Uint8Array(65536);
for (let i=1;i<65536;i++) pc[i]=pc[i>>1]+(i&1);
const count=x=>pc[Number(x&65535n)]+pc[Number((x>>16n)&65535n)]
             +pc[Number((x>>32n)&65535n)]+pc[Number(x>>48n)];
const F=(1n<<64n)-1n, qs=[];
for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)if((i>>1)!==(j>>1))
  for(let a=0;a<2;a++)for(let b=0;b<2;b++){
    let q=0n;
    for(let x=0;x<64;x++)if((x>>i&1)===a&&(x>>j&1)===b)q|=1n<<BigInt(x);
    qs.push(q);
  }
if(qs.length!==48) throw Error("query family");
const bad=Array.from({length:12},()=>new Set());
const good=Array.from({length:12},()=>new Set());
let visits=0;
function solve(A,B,d){
  if(count(A|B)<=1)return true;
  const n=count(A), nb=count(B);
  if(d===0||(d+1)*n+nb>(1<<d))return false;
  const k=A|(B<<64n);
  if(bad[d].has(k))return false;
  if(good[d].has(k))return true;
  visits++;
  const opts=[],seen=new Set(),lim=1<<(d-1);
  for(const q of qs){
    const u=A&q,v=B&q,na=count(u),p=count(v);
    const wy=d*na+p+n-na,wn=d*(n-na)+nb-p+na;
    if(wy>lim||wn>lim)continue;
    const a0=A^u,v0=B^v,k1=u|(v<<64n),k0=a0|(v0<<64n);
    if(seen.has(k1)||seen.has(k0))continue;
    seen.add(k1);
    if(!A&&((u|v)===(A|B)||(u|v)===0n))continue;
    opts.push([Math.max(wy,wn),Math.abs(2*na-n),wy,wn,u,v|a0,a0,v0|u]);
  }
  opts.sort((x,y)=>x[0]-y[0]||x[1]-y[1]);
  for(const [,,wy,wn,a,b,c,e] of opts)
    if(wy>=wn?solve(a,b,d-1)&&solve(c,e,d-1):solve(c,e,d-1)&&solve(a,b,d-1)){
      good[d].add(k);return true;
    }
  bad[d].add(k);return false;
}
if(solve(F,0n,11)||visits!==11181)throw Error("unexpected depth-11 census");
```
