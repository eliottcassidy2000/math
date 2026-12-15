# The exact last top-height layer in linear time

The [top-height binary-hull theorem](https://github.com/eliottcassidy2000/math/blob/0cbbfd978cc4e2b30acbd5da92372b6073ccdef7/research/gilbreath_top_height_binary_hull_exact_cooling_law.md) says that a cell can attain the known cap H only when its *whole* original source interval consists of 0 or H, and then the height in units of H is the Pascal XOR. It suggests binary search over depth. The stronger algorithm below computes the exact final depth **and all surviving sites in that layer in O(n)**, on any supplied finite cap-H row. It does not evaluate all intermediate heights.

## A binary run needs only its largest nonzero Newton index

Split the source row into maximal runs with entries 0 or H and divide those entries by H. On one binary run a of length L, write N=S+I, with S the forward shift and all calculations over F2; this gives the finite difference wherever its input hull fits. Define b_j=(N^j a)_0 for 0≤j<L. For a depth d and offset i with d+i<L,

```
(N^d a)_i = (S^i N^d a)_0 = XOR_{j⊆i} b_(d+j).
```

This follows by expanding S^i=(I+N)^i. Consequently if v is the largest index with b_v=1, the run's last nonzero row is depth v, and **every** valid site of depth v on that run is 1. Later rows vanish. If every b_j is zero, the run contributes nothing. Thus the last top-height layer of the whole source consists of intervals [l,r−v) from precisely those extremal runs [l,r) whose v attains the global maximum.

## Find v without the transform table

For length L>1 let J be the largest power of two *strictly less* than L. The top block b_(J+i), 0≤i<L−J, is the Pascal transform of the shorter word a_i XOR a_(J+i), 0≤i<L−J, by Lucas or N^J=I+S^J. Since the transform is unit triangular, this block is nonzero precisely if the shorter word is not identically zero. If it is nonzero, recurse on the shorter word and add J to the returned index. Otherwise discard the block and recurse on the first J entries. At length one read its bit.

Each step does at most L−J XORs; this is no more than the number of entries discarded on either branch. Scan and truncate the low branch without copying it. Recursing therefore uses at most L−1 XORs in total and only linearly many ordinary operations. Summing over disjoint runs proves the whole-row claim. Empty rows can be included: if the last nonempty row still has H, the reported first no-H row is the next, empty row. Worst-case sublinear input reads are impossible already for the all-zero row versus an unseen single H.

## Periodic boards

If there is an intermediate value in a period, cut at such a site and use the finite runs between cuts; no surviving H hull can cross one. If all inputs are 0 or H with period n, write n=2^s m, m odd. The binary row ever becomes zero iff it is already periodic with period dividing 2^s. Indeed, if N^t a=0 then N^(2^k) a=0 for a large enough k, so S^(2^k)a=a and the gcd of n and 2^k gives a period dividing 2^s. Conversely N^(2^s)=I+S^(2^s) vanishes under that period condition. In this finite-extinction case run the same recursion on one length-2^s block: the coefficients b_j vanish automatically for j≥2^s, so the last nonzero layer is constant across the *entire* periodic board. The fundamental period need not have been minimal when supplied.

## Actual prime replay

On the 262,144 half-gaps after prime 3 through 3,681,151, the known cap-2 row begins at depth 110. From that row the run algorithm confirms the first absence of 2 at depth 112 and finds **exactly two** surviving 2s at depth 111, at zero-based positions 141706 and 141707. They are the constant terminal row of one run. The longest extremal run had length 18, but a run's length alone does not give its horizon. The replay also checks exact final layers against all dense layers on 123,032 small finite integer inputs.

The [curried Pascal atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/curried-pascal-zero-defect-horizon.md) separates the whole response from one read. Here only its *highest* marked index matters for extinction. This shortcut assumes the row and cap are already supplied; it does not recover lower heights, derive the cap-2 row on infinite primes, or establish a uniform cooling depth or the prime-2 wall.

```js
function lastPascal(a){let shift=0;
 while(a.length>1){let H=1;while(2*H<a.length)H*=2;let e=0,b=Array.from({length:a.length-H},(_,i)=>{let z=a[i]^a[H+i];e|=z;return z;});if(e){shift+=H;a=b;}else a.length=H;}
 return a[0]?shift:-1;
}
function topLast(a,H){let d=-1,spans=[],runs=0;for(let l=0;l<a.length;){
 if(a[l]!==0&&a[l]!==H){l++;continue;}
 let r=l+1;while(r<a.length&&(a[r]===0||a[r]===H))r++;
 let t=lastPascal(Array.from(a.slice(l,r),v=>+(v===H)));runs++;
 if(t>=0&&t>=d){if(t>d)spans=[];d=t;spans.push([l,r-t]);}l=r;
 }return {d,spans,runs};
}
function dense(a,H){let d=-1,L=0,last=[];while(a.length){let cuts=[];for(let i=0;i<a.length;i++)if(a[i]===H)cuts.push(i);if(cuts.length){d=L;last=cuts;}a=a.slice(1).map((v,i)=>Math.abs(v-a[i]));L++;}return {d,last};}
let tests=0;for(let H=1;H<=4;H++)for(let n=1;n<=7;n++)for(let t=0;t<(H+1)**n;t++){let q=t,a=[];for(let i=0;i<n;i++){a.push(q%(H+1));q=Math.floor(q/(H+1));}let D=dense(a,H),C=topLast(a,H),sites=[];for(let [l,r] of C.spans)for(let s=l;s<r;s++)sites.push(s);if(D.d!==C.d||D.last.join()!==sites.join())throw Error("dense");tests++;}
const P=3681151,S=new Uint8Array(P+1);for(let p=2;p*p<=P;p++)if(!S[p])for(let j=p*p;j<=P;j+=p)S[j]=1;
let last=3,x=[];for(let p=5;p<=P;p+=2)if(!S[p]){x.push((p-last)/2);last=p;}
let a=Uint16Array.from(x),n=a.length,t=0,checks={};function cap(){let h=0;for(let i=0;i<n;i++)h=Math.max(h,a[i]);return h;}
let h=cap();while(h>2){if(checks[h]===undefined){const c=topLast(a.subarray(0,n),h);checks[h]={first:t,last:t+c.d};}for(let i=0;i+1<n;i++)a[i]=Math.abs(a[i]-a[i+1]);n--;t++;h=cap();}
const c=topLast(a.subarray(0,n),h);console.log({tests,n0:x.length,entry:t,cap:h,topLast:t+c.d,lastSites:c.spans.reduce((s,[a,b])=>s+b-a,0),witness:c.spans[0],runs:c.runs,checks});

```
