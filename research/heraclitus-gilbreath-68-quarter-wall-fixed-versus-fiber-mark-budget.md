# Sharp side-mark budgets for the extremal cap-seven quarter wall

[Lagrange's quarter-wall ledger](https://github.com/eliottcassidy2000/math/blob/a08e5f8b25f04e4ea15017f3add9a6ce17de425d/research/lagrange-gilbreath-68-gap-quarter-wall-parity-switch-ledger.md) finds the first phase-marked collision at depth 46, long before individual visible switches disappear. This note prices the exact repair by binary side reads. Keep the six CRT start phases and all 3,904 admissible gap words. The recovery target is the initial quarter-wall parity tape, not the original gap word: distinct gap words can already share it at depth zero.

A receipt contains the phase and the entire depth-d binary row. Additional reads can only ask for individual bits of the initial tape. A **universal** bank names the same coordinates before seeing any receipt. A **receipt-specific** bank sees the phase and depth row before naming its extra coordinates, but need not adapt to any of the extra answers. Here are the optimal worst-case budgets:

| Depth | Distinct phase/row receipts | Largest distinct-tape fiber | Universal bank | Receipt-specific bank |
|---|---:|---:|---:|---:|
| 0–45 | 928 | 1 | 0 | 0 |
| 46 | 640 | 2 | 1 | 1 |
| 47–58 | 320 | 4 | 4 | 2 |
| 59 | 224 | 8 | 6 | 3 |
| 60 | 160 | 8 | 6 | 3 |
| 61 | 80 | 14 | 8 | 4 |
| 62 | 40 | 28 | 12 | 5 |
| 63–65 | 20 | 56 | 16 | 6 |
| 66 | 16 | 64 | 17 | 6 |
| 67 | 8 | 128 | 18 | 7 |

At the very first loss, coordinate 8 or 59 (zero-indexed) works for every receipt. At depth 47 the universal budget jumps from one to four, but two coordinates suffice once the receipt is known. At depth 67 it takes 18 universally, versus seven after the receipt. Adaptivity to the side-read answers cannot improve the worst case because a maximum fiber already meets the elementary information lower bound.

## Why the bounds are exact

First deduplicate by phase and initial tape; the remaining 928 targets are not confused with the 3,904 gap words. In one receipt, two different initial tapes stay indistinguishable exactly when the read coordinates miss the support of their XOR. A universal optimum is therefore a minimum hitting set of the union of all such supports. Drop supports containing a smaller support. Branch on the coordinates of any remaining support; at each step exactly one of those coordinates is necessary. Exhausting depths below a given budget proves the lower bound. For example, at depth 47 there are four disjoint necessary supports {43,44,59,60}, {8,9,56,57}, {20,21,36,37}, {30,31,46,47}; {8,20,30,59} meets all supports.

For receipt-specific reading use linear elimination on translates of the individual fiber over F₂. If its affine-span rank is h, h pivot coordinates distinguish its elements since the restriction of the coordinate projection is injective on the whole difference space. The exact census gives h=ceil(log₂ |fiber|) for **each** receipt at all depths. Thus no search over decision trees is necessary, and the result is stronger than just matching the largest fiber. For instance at depth 63 the 20 fibers consist of 12 sets of size 56 and affine rank 6, and eight of size 32 and rank 5.

The cap-seven wheel and these parity repairs apply to the finite admissible family. They establish neither actual prime realization nor the unrestricted Gilbreath conjecture. Compare the [named-switch compression](https://github.com/eliottcassidy2000/math/blob/94c7865a67aedcd4d0ac80bd856a7926c11162f1/research/weil-gilbreath-cap-seven-68-core-switch-pairs-and-clauses.md), which keeps the actual choices, rather than recovering only the binary tape.

## Exact replay

Use the word-array generator in [the pinned six-phase traceback](https://github.com/eliottcassidy2000/math/blob/5ecb5f70b6b26f0105dd3775693ba3566a4f0aa1/research/gilbreath-cap7-no-68-run-through-223e18.md), stopping before `const group={}`. Append the following as a function body or change the final return to a print, run, and verify the table; keys in the final column are fiber-size:affine-rank. Entries under the fifth field give one optimal universal coordinate set.

```js
const W=new Map();
const D=x=>x.slice(1).map((v,i)=>v^x[i]);
for(const {start,p} of words){
 const g=p.slice(1).map((x,i)=>x-p[i]),z=g.map(g=>g>>1&1),key=start+":"+z.join("");
 if(!W.has(key)) W.set(key,{start,z});
}
const rows=[...W.values()];for(const a of rows)a.y=a.z;
const ans=[], witnesses={};
for(let d=0;d<68;d++){
 const groups=new Map();for(const {start,z,y} of rows){const k=start+":"+y.join("");if(!groups.has(k))groups.set(k,[]);groups.get(k).push(z);}
 if(d>=46){
 const sets=new Set();let max=0,pairs=0;
 for(const L of groups.values()){max=Math.max(max,L.length);for(let i=0;i<L.length;i++)for(let j=i+1;j<L.length;j++){pairs++;let a=0n;for(let k=0;k<68;k++)if(L[i][k]^L[j][k])a|=1n<<BigInt(k);sets.add(a);}}
 const pop=n=>{let s=0;for(;n;n&=n-1n)s++;return s;};
 const sorted=[...sets].sort((a,b)=>pop(a)-pop(b));
 const minimal=[];
 for(const x of sorted)if(!minimal.some(y=>(x&y)===y))minimal.push(x);
 function search(A,b,r){if(!A.length)return r;if(!b)return null;const x=A[0];for(let y=x;y;y&=y-1n){const z=y&-y;const ans=search(A.filter(m=>!(m&z)),b-1,r|z);if(ans!==null)return ans;}return null;}
 let k=0,m;while((m=search(minimal,k,0n))===null)k++;
 const pos=x=>Array.from({length:68},(_,i)=>i).filter(i=>x>>BigInt(i)&1n);
let rf={};for(const L of groups.values()){
 const piv=new Map();for(const row of L){let X=0n;for(let j=0;j<68;j++)if(row[j]^L[0][j])X|=1n<<BigInt(j);
 while(X){let b=X&-X;if(piv.has(b))X^=piv.get(b);else{piv.set(b,X);break;}}}
 let key=L.length+":"+piv.size;rf[key]=(rf[key]??0)+1;}

 ans.push([d,groups.size,max,k,pos(m),rf]);
 if(d===46||d===63||d===67)witnesses[d]=minimal.map(pos);
 }
 for(const r of rows)r.y=D(r.y);
}
for(const row of ans)for(const key in row[5]){const [s,h]=key.split(':').map(Number);if(h!==Math.ceil(Math.log2(s)))throw Error('affine rank mismatch');}
return {ans,witnesses};
```
