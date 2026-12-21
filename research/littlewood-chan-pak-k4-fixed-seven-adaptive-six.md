# One-eighth wedge on K4: seven fixed reads, six adaptive reads

[Euler's six-read decision tree](https://github.com/eliottcassidy2000/math/blob/6ff370b0285bd5bd3bfaabbe3f354adf4620346f/research/euler-k4-strong-border-six-adaptive-reads.md) leaves open whether another choice of six *fixed* probes also works. In exactly that sparse bank, no such choice exists. Seven fixed probes suffice:
```
3082, 920, 3144, 2058, 3083, 280, 531
```
They yield 64 distinct transcripts. The strong host and the bit read are unchanged: every positive cross graph is a subset of the permitted alternating path, the wrapper has nine vertices, and the read is (H−1)/2 mod 2.

## Exhaustive lower bound

A successful six-probe readout on 64 cores must hit every bit word once. Therefore every s-subset of its probes separates the cores into 2^s equally sized fibers. In particular each probe must be balanced. Complementary or identical reads are redundant and can be identified. Of the 193 physical probes, 62 balanced truth tables survive this identification. Enumerate balanced subsets in increasing probe order, retaining an extension only when it splits *each current fiber* in half. The counts for sizes 0 through 6 are
```
1, 62, 829, 1272, 113, 7, 0
```
So even allowing six entirely different first probes cannot eliminate the adaptive advantage. This is not a claim about fixed queries with arbitrary nonsparse cross graphs or about recovering the core from full integer path counts. The two-half split is exactly the resource distinction: the reusable summary has six bits, but six predetermined legal measurements cannot realize all 64 transcripts.

## Replay

Run this immediately after Euler's replay, which defines the map A from physical cross masks to their 64-bit truth tables. This check neither uses his decision tree nor restricts the first five probes to his choices.

```js
const full=(1n<<64n)-1n;
const wt=x=>{let n=0;for(;x;x&=x-1n)n++;return n;};
const reps=new Map;
for(const [q,b] of A)if(wt(b)===32){
  const key=b<(b^full)?b:b^full;
  if(!reps.has(key))reps.set(key,q);
}
const depth=Array(7).fill(0);
function walk(fibers,candidates,s){
  depth[s]++;
  if(s===6)return;
  const want=32>>s;
  for(let i=0;i<candidates.length;i++){
    const b=candidates[i];
    const next=fibers.flatMap(z=>[z&b,z&~b]);
    walk(next,candidates.slice(i+1).filter(c=>next.every(z=>wt(z&c)===want/2)),s+1);
  }
}
walk([full],[...reps.keys()],0);
const fixed=[3082,920,3144,2058,3083,280,531];
const classes=new Set(Array.from({length:64},(_,x)=>fixed.reduce(
  (v,q,j)=>v|(Number(A.get(q)>>BigInt(x)&1n)<<j),0)));
if(A.size!==193||depth.join()!=="1,62,829,1272,113,7,0"||classes.size!==64)throw Error("census");
console.log(depth,classes.size);
```
