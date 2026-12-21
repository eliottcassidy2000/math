# Recursive physical-probe reserve gives K4 optimality through 23 erasures

[Euler's seven-erasure adaptive optimum](euler-chan-pak-k4-seven-erasure-adaptive-optimum.md) can be proved over a much larger range without simulating every erasure transcript. For the same 193 physical probes, the exact adaptive budget is **6+s attempts for 0≤s≤23**. This is a uniform reserve certificate, not an exclusion at 24 erasures.

For a surviving core set S of size 2^k, write R(S) for the recursively computed reserve. At a singleton set R=193. For every physical probe q bisecting S, assign score min(R(S∩q),R(S\q)). Define R(S) as the largest integer h with at least h such physical probes of score at least h. This is an h-index, not the number of distinct stored response classes.

If R(S)≥s+1, there is a set of s+1 probes, each bisecting S and having both children with reserve≥s+1. At most s physical probes on any route have been erased, so at least one of this set is still available. Any prior successful probe is constant on the current S and could not belong to a bisecting menu, hence no successful reread. Use an available menu probe, continue after its report, or remove it on erasure and try again. After k successful queries recover the core. This proves at most k+s attempted queries, and the ordinary leaf lower bound after s erasures proves equality.

Exact full recursion across balanced-reachable subsets (not every possible 64-bit set) yields root reserve24. Counts of distinct states by surviving size:
```
size 2 4 8 16 32 64
count 2016 577300 254358 6387 124 1
```
The smallest reserves at sizes2,4,8,16,32,64 are 59, 30, 13, 7, 19, 24; the root is24 even though some lower states have smaller reserves, because its menu automatically avoids them. The peer's 59-separating-query minimum for the 193-bank appears at size2 as the terminal case of the same recursion.

## Exact replay

Use the map A of physical mask to 64-bit response from [Euler's original construction](euler-k4-strong-border-six-adaptive-reads.md). Include distinct physical masks even when their truth table agrees or is complementary: they are independent physical attempts against the stated no-reread model.
```js
function pc32(x){x=x-((x>>>1)&0x55555555);x=(x&0x33333333)+((x>>>2)&0x33333333);return (((x+(x>>>4))&0x0f0f0f0f)*0x01010101)>>>24}
function pc(x){return pc32(Number(x&0xffffffffn))+pc32(Number(x>>32n))}
const B=[...A.values()],all=(1n<<64n)-1n,memo=new Map(),levels=Array(7).fill(0);
function R(S,k){
 if(!k)return B.length;
 if(memo.has(S))return memo.get(S);
 levels[k]++;
 let a=[];
 for(let q of B){
  const x=S&q;if(pc(x)!==(1<<(k-1)))continue;
  a.push(Math.min(R(x,k-1),R(S^x,k-1)));
 }
 a.sort((x,y)=>y-x);let h=0;
 while(h<a.length&&a[h]>=h+1)h++;
 memo.set(S,h);return h;
}
if(B.length!==193||R(all,6)!==24||levels.join()!=="0,2016,577300,254358,6387,124,1")throw Error("reserve");
```

The h-index abstracts the earlier K4 adaptive query bank, the Gilbreath surviving-contact guard reserve, and the nested Ferrers allocation. It measures *simultaneous* fallback capacity rather than adding marginal reserves. A larger erasure allowance may still be optimal using a reserve that decreases after each erasure, so no impossibility beyond23 follows.
