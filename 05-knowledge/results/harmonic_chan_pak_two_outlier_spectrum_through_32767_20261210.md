# Two-outlier Chan–Pak coverage through 32,767

December 10, 2026. [Shannon's capped-state certificate](chan_pak_two_outlier_exact_capped_spectrum_1023_20261210.md) reached 1,023. Using the same exact automaton, a bounded construction search reached **every positive odd value through 32,767 except 7 and 21**, using at most eleven backbone vertices and two marks, hence at most thirteen vertices overall. The two excluded values are already excluded for arbitrary tournaments by [the Busch-bound argument recorded in the repo](../../06-writeups/research-document-for-mathematicians.md#8-permanent-gaps-h--7-and-h--21-are-impossible); no new absence assertion relies on our finite search cutoff.

**[All 16,382 witness words](harmonic_chan_pak_two_outlier_witnesses_through_32767_20261210.tsv).** The two marks form the ascending arc, and each base-4 digit specifies which mark or marks are beaten by its backbone vertex. The table is sorted by target, not claimed to be shortest. Every row was checked with an independent plain subset-and-last-vertex DP, without reusing the fixed-outlier count.

The search used a stack-reused depth-first traversal of the two-mark state transitions, stopping as soon as every allowed target appeared. A branch whose accepting count exceeded 32,767 was discarded, since an induced one-vertex extension cannot reduce H. Clipping transition entries at 32,768 commutes with all the nonnegative sums. The successful traversal visited 2,963,932 candidate transitions at depth cap twelve. The final recorded witnesses used depth at most eleven. Since this certifies explicit existence for every allowed target and the only missing targets already have independent global exclusions, an exhaustive search at larger lengths is not needed for this interval.

## Direct replay (Node.js)

Save the TSV beside this code. The test verifies each row's path count and verifies that every allowed odd value in the interval appears exactly once.

```js
const fs=require("node:fs");
function fromDigits(w){const n=w.length+2;return Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>{
 if(i===j)return 0;
 if(i<2&&j<2)return i<j?1:-1;
 if(i>=2&&j>=2)return i<j?1:-1;
 if(i<2)return (+w[j-2]>>i&1)?-1:1;
 return(+w[i-2]>>j&1)?1:-1;
}));}
function H(S){
const n=S.length,N=1<<n,out=S.map(r=>r.reduce((a,x,i)=>a+(x>0?1<<i:0),0));const dp=new Float64Array(n*N);
for(let i=0;i<n;i++)dp[(1<<i)*n+i]=1;
for(let mask=1;mask<N;mask++){let s=mask;while(s){const b=s&-s,i=31-Math.clz32(b),h=dp[mask*n+i];s^=b;if(!h)continue;
let t=out[i]&~mask;while(t){const a=t&-t,j=31-Math.clz32(a);t^=a;dp[(mask|a)*n+j]+=h;}}}
return dp.slice(-n).reduce((s,h)=>s+h,0);}
function verify(entries){let num=0;for(const [h,w] of entries){if(H(fromDigits(w))!==h)throw Error(h+":"+w);num++;}return num;}
const lines=fs.readFileSync("harmonic_chan_pak_two_outlier_witnesses_through_32767_20261210.tsv","utf8").trimEnd().split("\n");
if(lines.shift()!=="H\tword")throw Error("header");
const seen=new Set();
const entries=lines.map(l=>{
 const [h,w]=l.split("\t");if(!/^[0-3]{0,11}$/.test(w)||seen.has(+h))throw Error(l);
 seen.add(+h);return [+h,w];
});
for(let h=1;h<=32767;h+=2)
 if(seen.has(h)!==(h!==7&&h!==21))throw Error("coverage "+h);
if(entries.length!==16382||verify(entries)!==16382)throw Error("size");
```

This is a finite range theorem for a particularly simple class of tournaments. It does not show the two-outlier words hit all positive odd targets beyond the certified interval.
