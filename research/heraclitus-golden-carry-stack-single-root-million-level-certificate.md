# One radical for a million Zeckendorf carry levels

[Paley's certificate](https://github.com/eliottcassidy2000/math/blob/ffe19d11729adbfc1b2378b935bf98a5d3ee7348/research/zeckendorf-carry-stack-first-triple-certified-tail.md) gives the first triple (1,3,23) and excludes four marks through level 2048. Here the same cylinder model has **no four-mark stack through level 1,048,576**, improving the Haar upper bound from 2^(-2048) to 2^(-1048576). This is a finite certificate, not an exclusion at every level or a Gilbreath prime-wall bound.

## One exact extraction

Put α=(√5−1)/2, T=2^P with P=2K+4, and A=floor(Tα). One integer square root gives A=(isqrt(5T²)−T) // 2. For u=2^h−1 and m=floor(uα), |m²+um−u²|≥1 because the conjugate is irrational. Factoring gives uα−m≥1/(3u), using m+u(1+α)≤√5 u<3u. Thus the truncation error u(α−A/T)<u/T<1/(3u) does not change the floor for any h≤K. Consequently c_h=floor(uA/T).

Write A as an exactly P-bit string s. The integer c_h is the first h bits, interpreted numerically, minus a borrow bit. That bit is 1 exactly when the zero-padded suffix starting at h is lexicographically smaller than the full s (compare zero-based positions). If the suffix matches the beginning for its entire length, padding is at most the original tail. In that case, **a borrow is still required if the omitted tail of s has any 1**. In the range h≤K no full match can occur: such a match would make the fractional part of 2^h A/T differ from A/T by at most 2^(−(P−h)). This would give |uα−m'|<2u/T+1/T for some integer m', violating |uα−m'|≥1/(3u+1) (the same norm argument for a nearest integer). The replay computes every borrow with one linear-time longest-common-prefix scan (the Z array).

For each h, use its low b bits to select earlier candidates at levels j≥b, and compare the low j bits exactly, newest candidate first. Levels j<b are checked directly. This is bucketing, not a probabilistic equality test. The deepest containing cylinder determines the parent and adds exactly one to its depth. No earlier level can be a parent if its low b bits disagree. Memory is O(K) machine words and one O(K)-bit radical; the comparisons in large buckets are exact. For an asymptotically bounded alternative, reverse the bitstream and sort the finite words representing c_h least-significant bit first. Each virtual word consists of a uniform run, one changed bit if present, and a contiguous substring of the reversed digit stream (subtracting one changes just the initial run of zeros and its next bit). A suffix array with LCP queries compares the substrings; comparisons skip uniform runs using a precomputed run table. In lexicographic order with proper prefixes first, the earlier cylinders on the longest-prefix stack give the parents, avoiding bucket collisions altogether.

| Largest level | Depth 1 | Depth 2 | Depth 3 | Depth ≥4 |
|---:|---:|---:|---:|---:|
| 2,048 | 432 | 1,136 | 480 | 0 |
| 65,536 | 14,060 | 37,267 | 14,209 | 0 |
| 262,144 | 56,675 | 148,466 | 57,003 | 0 |
| 1,048,576 | 227,113 | 593,623 | 227,840 | 0 |

The two runs with different bucket sizes agree through 262,144. With b=26 the million-level scan makes 8,249 bucket-candidate comparisons. A hypothetical fourth occurrence must therefore include a cylinder at some h>K. Its Haar measure is bounded by Σ_(h>K)2^(−h)=2^(−K). No assertion about binary normality or prime gaps is required.

## Exact replay (JavaScript)

~~~js
function isqrt(n){
  if(n<2n)return n;
  let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));
  for(;;){const y=(x+n/x)>>1n;if(y>=x)return x;x=y;}
}
function census(K,b=24){
  const p=2*K+4, P=BigInt(p), N=1n<<P;
  const A=(isqrt(5n*N*N)-N)/2n;
  const s=A.toString(2).padStart(p,"0");
  const z=new Uint32Array(p);
  for(let i=1,l=0,r=0;i<p;i++){
    if(i<r)z[i]=Math.min(r-i,z[i-l]);
    while(i+z[i]<p && s[z[i]]===s[i+z[i]])++z[i];
    if(i+z[i]>r){l=i;r=i+z[i];}
  }
  const short=[], groups=new Map(), depths=new Uint8Array(K+1),
    parent=new Uint32Array(K+1), counts=[0], marks=[];
  const mod=1<<b, mask=mod-1, cuts=[2048,16384,65536,262144,K];
  const out=[];let lo=0, comparisons=0;
  for(let h=1;h<=K;h++){
    const j=z[h]; if(h+j>=p)throw Error('unexpected full suffix match');
    const delta=(h+j<p && s[h+j]<s[j])?1:0;
    lo=((lo<<1)|(s.charCodeAt(h-1)&1))&mask;
    const key=(lo-delta)&mask;
    let best=0;
    for(let i=1;i<short.length;i++)if((key&((1<<i)-1))===short[i])best=i;
    const matches=groups.get(key);
    if(matches)for(let t=matches.length-1;t>=0;--t){
      const q=matches[t];++comparisons;
      if(q===b || ((BigInt("0b"+s.slice(h-q,h))-BigInt(delta))&((1n<<BigInt(q))-1n))===((BigInt("0b"+s.slice(0,q))-BigInt((q+z[q]<p && s[q+z[q]]<s[z[q]])?1:0))&((1n<<BigInt(q))-1n))){best=q;break;}
    }
    parent[h]=best;const d=depths[h]=1+depths[best];
    counts[d]=(counts[d]??0)+1;
    if(d>=4 && marks.length<12){const v=[];for(let i=h;i;i=parent[i])v.push(i);marks.push(v.reverse());}
    if(h<b)short[h]=key&((1<<h)-1);
    else if(matches)matches.push(h);
    else groups.set(key,[h]);
    if(cuts.includes(h))out.push([h,counts.slice(),comparisons]);
  }
  return {out,marks,firstTriple:[parent[parent[23]],parent[23],23]};
}
const main=census(1048576,26);
const overlap=census(262144,24);
if(main.marks.length||overlap.marks.length||
   String(main.out.at(-1))!=="1048576,0,227113,593623,227840,8249"||
   String(main.firstTriple)!=="1,3,23"||
   String(overlap.out.at(-1).slice(0,2))!==String(main.out.at(-2).slice(0,2)))
  throw Error("carry census failure");
console.log(main);
~~~
