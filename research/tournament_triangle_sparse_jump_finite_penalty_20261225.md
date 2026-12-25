# Sparse jump price in strong directed-triangle partitions

2026-12-25. Exact finite comparison strengthening the consecutive seam chain result [Parmenides](https://github.com/eliottcassidy2000/each-problem/commit/09bd4b1b69c8c6d28eeedc6ec45700d678bbde5c). Independent Perron-vector comparison was also reported concurrently by Hadamard; here the comparison is entrywise and gives a finite multiplicative penalty.

Let d ordered directed triangles have all cross arcs forward except one back arc on each successive pair of selected contact blocks 0=i0<i1<...<ir=d−1. This makes the tournament strong. Every consecutive cut has exactly one backward arc. Let q be the total number of skipped blocks. Write H_chain(d) for the optimal consecutive-chain count (F^d)₀₀.

**Theorem:** H ≥ (5/4)^q H_chain(d). In particular at any finite d the best model has no skipped triangle, not merely the same asymptotic exponential base.

Proof: count vertex-disjoint odd directed cycles with weight 2 per cycle (odd-cycle packing identity). At a contact block use the three states empty/even/odd for the unique possible open cycle crossing the cut. The three port cases are the matrices from the cited chain proof:
```
S = [[3,1,2],[4,2,2],[2,2,2]]
F = [[3,1,2],[4,1,3],[2,1,1]]
R = [[3,1,2],[4,2,3],[2,1,2]]
W = [[3,0,0],[0,6,6],[0,6,6]]
```
At a skipped block, with no open cycle, only omit or use the internal triangle (weight 3). With an open cycle, its descending arc bypasses this block; its forward portion can bypass it (weight 3) or traverse any of three directed paths of each length 1,2,3 (including singleton). Thus even and odd contributions are each 6. It cannot start or close there. This gives W. At every contact block the local port reasoning stays identical: the two relevant backward arcs are still the unique ones across adjacent cuts; the forward path is nondecreasing. An invalid length-two closure would be even and contributes nothing.

All four matrices preserve the cone of nonnegative x with x_even≥x_odd. Sx≥Fx there; R≥F entrywise. Applying right-to-left reduces all contacts to F without increasing H; first and last use the common boundary row/column.

Now the exact matrix inequality F W^a F ≥ (5/4)^a F^(a+2), entrywise for a≥1. For a=1:
```
FWF = [[135,45,90],[180,60,120],[90,30,60]]
F^3 = [[97,34,63],[126,44,82],[68,24,44]]
```
The smallest ratio is 30/24=5/4. For a=2 direct multiplication gives min entrywise ratio 9/4>25/16. For a≥3 use W^a=3^a E₀₀+(12^a/2)J_active with a 2×2 all-ones active block. The active part of FWF alone is [[108,36,72],[144,48,96],[72,24,48]]≥F³. Consequently F W^a F≥12^(a−1)F³. Since F²≤8F (entrywise), F^(a+2)≤8^(a−1)F³. Their ratio is at least (3/2)^(a−1)≥(5/4)^a for a≥3. Each maximal skip run has an F on both ends, and replacing F W^a F by its lower bound leaves a string of F's, so even consecutive runs sharing the endpoint cause no difficulty. Multiply all penalties.

The only way to improve the 1.900520706... normalized exponential upper base is therefore to leave the exactly-one-backward-arc-per-cut class; this does not decide arbitrary branching or overlapping seams.

## Independent physical controls

Single long reversal from first to final triangle: counts at d=2,3,4,5 are 17,135,1377,15795. Separately all 16 labeled seam trees at d=4 (144 rotationally normalized port assignments) give minimum 553 for the consecutive path; among all other trees min=845. At d=5 all 125 labeled seam trees and 3,375 rotationally normalized port assignments likewise give the consecutive path minimum 3153; every other tree costs at least 4821 (two minimizers up to reversal: seams 01,02,23,34 and 01,12,24,34). These scans are not a theorem for arbitrary d.

```js
function census(d){const n=3*d,N=1<<n,bits=Array.from({length:d},(_,i)=>i),pairs=[];for(let i=0;i<d;i++)for(let j=i+1;j<d;j++)pairs.push([i,j]);const base=new Int32Array(n);for(let i=0;i<n;i++)for(let j=0;j<n;j++)if((i/3|0)<(j/3|0)||((i/3|0)===(j/3|0)&&j%3===(i+1)%3))base[i]|=1<<j;
const dp=new Float64Array(N*n);function H(A){dp.fill(0);for(let i=0;i<n;i++)dp[(1<<i)*n+i]=1;let sum=0;for(let s=1;s<N;s++){let x=s;while(x){let z=x&-x,i=31-Math.clz32(z),v=dp[s*n+i];x^=z;if(!v)continue;if(s===N-1){sum+=v;continue}let rem=A[i]&~s;while(rem){let y=rem&-rem,j=31-Math.clz32(y);dp[(s|y)*n+j]+=v;rem^=y}}}return sum}
let out=[],tot=0;function rec(E,start){if(E.length===d-1){let tag=1;for(let it=0;it<d;it++)for(let [a,b] of E){if(tag&(1<<a)||tag&(1<<b))tag|=(1<<a)|(1<<b)}if(tag!==((1<<d)-1))return;let mul=0,min=Infinity,max=0,best=null,deg=Array(d).fill(0),A=base.slice(),ports=[];function go(k){if(k===E.length){let h=H(A);mul++;if(h<min){min=h;best=ports.slice()}max=Math.max(max,h);return}let [a,b]=E[k];for(let i=0;i<(deg[a]?3:1);i++)for(let j=0;j<(deg[b]?3:1);j++){let u=3*a+i,v=3*b+j;A[u]^=1<<v;A[v]^=1<<u;deg[a]++;deg[b]++;ports.push([i,j]);go(k+1);ports.pop();deg[a]--;deg[b]--;A[u]^=1<<v;A[v]^=1<<u}}go(0);tot+=mul;out.push({E:E.map(x=>x.join("")),min,max,mul,best});return}for(let i=start;i<pairs.length;i++)rec([...E,pairs[i]],i+1)}rec([],0);out.sort((a,b)=>a.min-b.min);return {d,tot,out}}

console.log(census(4));
console.log(census(5));
```

## Structural bridge

The local cone is a valid reusable boundary certificate, but merely having a low-cost/low-weight transfer on average is not enough. Compare [adaptive ternary prefix covers](https://github.com/eliottcassidy2000/math/commit/a2df37726f49f1be76ee1dfb7ebd2952307b7eb5), where all exceptional cylinders must close before concatenation; here the entrywise inequality allows replacement in *any* surrounding context. The [archived odd-cycle count proof](https://github.com/eliottcassidy2000/math/blob/8220b8771007c298a1da414377d0a6e65fd1192f/07-reflections/thm343-complete-proof-via-scc.md) and [finite deletion residues](https://github.com/eliottcassidy2000/math/commit/ba941db855de723cda5c57b5369263c8cb72e0b1) distinguish named cycle state from coarse congruences. The skip transfer is a precise example of such a named state.
