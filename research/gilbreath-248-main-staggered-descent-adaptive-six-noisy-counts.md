# Adaptive raw intervals reduce the joint collar and staggered descent from eight to six

This extends [Nemenyi’s fixed certificate](https://github.com/eliottcassidy2000/math/blob/b073e150fb4feb4d249151f1c8cb041ed6a7e303/research/nemenyi_gilbreath_joint_collar_satellite_raw_count_fault_price.md) on the depth-172 fixture at the 248-gap anchor. Report the main collar cap breach and the status of the first late staggered descent. The main breach is present exactly if the switches at +44,+48,+50 are all off; the late descent fails iff +98 is switched from four to zero. These are two independent outputs on the supplied height palette, not all the current cone reports, not cooling dates, and not the horizontal satellite panel.

The exact worst-case cost under one arbitrary wrong ordinary interval answer is **six adaptive reads**, both to decide whether the report equals the actual reference and to recover the entire pair of verdicts. Eight was the optimal fixed price even for the reference check.

- For the lower bound, freeze all switches except (44,46,48,50,52,98), with signs (+,+,−,−,+,−) in units of four. Every contiguous query, including one crossing the packets, meets these sites in an interval or in nothing. The first assertion in the replay exhausts all such queries and response branches and rules out depth five even for the weaker reference check.
- The upper bound uses only the four early sites (44,46,48,50) with signs (+,+,−,−), and the separate singleton +98 of sign −. Each interval from an early marked site through another early marked site avoids any outside switch. Thus all ten interval forms on the four early sites plus the singleton at +98 are available uniformly on the full palette. The second assertion finds a depth-six decision tree recovering *both* verdicts. Keeping the first successful query at each recursive state constructs a policy. A spanning query is not needed for the optimal upper bound.

A state records masks of inputs consistent with zero or one lie. If M is the set on which a candidate answer is correct, the successor is (clean & M, (spent & M) | (clean & ~M)). There is also an out-of-alphabet response class M=0. Constant queries need not be included: even with possible lies, the truthful response to a constant query leaves the state unchanged. This proof is for the supplied finite switch model; it does not certify the prime baseline or the entire guard.

```js
function run(k,used,sg,mask,cap,cert) {
const N=1<<k, all=(1n<<BigInt(N))-1n;
const f=x=>+!(x&mask)+2*(x>>(k-1)&1);
const labels=[0n,0n,0n,0n], pm=[];for(let x=0;x<N;x++){pm[x]=1n<<BigInt(x);labels[f(x)]|=pm[x];}
const lvl=used.map(q=>{const v=new Map();for(let x=0;x<N;x++){ let s=0;for(let j=0;j<k;j++)if((x&q)>>j&1)s+=sg[j];v.set(s,(v.get(s)??0n)|pm[x]);}return [...v.values(),0n]});
const memo=new Map();function win(z,o,d) {const m=z|o;if(cert? ((m&labels[f(0)])===0n || (m&~labels[f(0)])===0n):labels.filter(v=>(v&m)!==0n).length<=1)return true;if(!d)return false;
const key=(BigInt(d*N)<<BigInt(2*N))|(z<<BigInt(N))|o;if(memo.has(key))return memo.get(key);
const val=lvl.some(v=>v.every(b=>win(z&b,(o&b)|(z&~b),d-1)));memo.set(key,val);return val;}
return [win(all,0n,cap),memo.size];
};const q=(k)=>Array.from({length:k},(_,i)=>Array.from({length:k-i},(_,j)=>((1<<(j+1))-1)<<i)).flat();
const configs = [
 [6,q(6),[1,1,-1,-1,1,-1],13,5,true,false],
 [5,[...q(4),16],[1,1,-1,-1,-1],13,6,false,true]
];
for(const [k,queries,sg,m,d,cert,expected] of configs)
 if(run(k,queries,sg,m,d,cert)[0]!==expected)throw Error([k,d,cert]);
```
