# Adaptive seed reads save work on the marked Collatz spill, but not depth

This is the staged physical-bit counterpart to the [fixed bank](https://github.com/eliottcassidy2000/math/blob/66d3c0edcc4c26e3805777229ac687db823e7685/research/collatz-post-spill-sharp-fixed-seed-bit-routing.md). Hold the rung k, the known residue branch, and the earlier marked setup fixed. Classify the same three possible dyadic guard outcomes on each branch by querying distinct binary digits of m, where Z=9^k m. The branch itself is free side information; testing a gate is **not** a free oracle.

* Worst-case optimal depths are still **6 and 5**. Stage ordering does not improve these.
* For the uniform low-bit disks, the exact optimal mean costs vary by rung. Branch one uses 134–154 reads across its 64 low-bit seeds (mean 2.09375–2.40625), against 384 fixed reads. Branch two uses 70–90 reads across 32 seeds (mean 2.1875–2.8125), against 160 fixed reads.
* The respective total-cost sequences have periods 32 and 8 in k. If the earlier gate has already been decided positively by any other means, the last decision still takes just one bit, on 7/64 or 7/32 of the corresponding original disk. This is a count of seeds needing the **later dyadic gate**, not an estimate of the cost of a legal ternary tape or integer square check.

| k modulo 32 | total for 64 first-branch seeds | total for 32 second-branch seeds |
|---:|---:|---:|
| 0 | 150 | 90 |
| 1 | 154 | 90 |
| 2 | 154 | 70 |
| 3 | 138 | 70 |
| 4 | 134 | 86 |
| 5 | 134 | 86 |
| 6 | 134 | 74 |
| 7 | 150 | 74 |
| 8 | 154 | 86 |
| 9 | 154 | 86 |
| 10 | 154 | 74 |
| 11 | 138 | 74 |
| 12 | 134 | 90 |
| 13 | 138 | 90 |
| 14 | 138 | 70 |
| 15 | 150 | 70 |
| 16 | 154 | 90 |
| 17 | 150 | 90 |
| 18 | 150 | 70 |
| 19 | 134 | 70 |
| 20 | 138 | 86 |
| 21 | 138 | 86 |
| 22 | 138 | 74 |
| 23 | 154 | 74 |
| 24 | 150 | 86 |
| 25 | 150 | 86 |
| 26 | 150 | 74 |
| 27 | 134 | 74 |
| 28 | 138 | 90 |
| 29 | 134 | 90 |
| 30 | 134 | 70 |
| 31 | 154 | 70 |

There is one decision-tree subproblem for each partial assignment of relevant bits. If all compatible residues have the same label, stop at no further cost. Otherwise test each as-yet-unread bit with both answers present. For worst depth take the minimum over one plus the larger child depth. For total cost, a read costs the number of compatible residues; add the two child costs and minimize independently. These recurrences are exact because the first read partitions the entire remaining finite disk. Since the worst-depth optima equal the total number of relevant physical bits, every no-reread optimal-total tree already achieves the worst-depth optimum. The low-bit disks have uniform weights in the marked Pell parametrization by the [full-disk identity](https://github.com/eliottcassidy2000/math/blob/d9f68efc5334969a7cbf258a70c0607bd4e81e3e/research/collatz-fixed-rung-full-dyadic-seam-refinements-on-pell-rays.md). The code checks all 128 multiplier classes and then verifies the smaller periods in the costs.

~~~js

function opt(r){const M=new Map();function d(s,v){let a=r.filter(([x])=>(x&s)===v);if(!a.some(x=>x[1]!==a[0][1]))return [0,0,[]];const h=s*1024+v;if(M.has(h))return M.get(h);let p=100,t=1e9,arr=[];for(let j=4;j<=9;j++){let b=1<<j;if(s&b||!a.some(([x])=>x&b)||!a.some(([x])=>!(x&b)))continue;let u=d(s|b,v),w=d(s|b,v|b),c=Math.max(u[0],w[0])+1,z=a.length+u[1]+w[1];if(c<p){p=c;arr=[];}if(c===p)arr.push(j);t=Math.min(t,z);}const z=[p,t,arr];M.set(h,z);return z;}return d(0,0);}
const F=new Set([241,273,401,497,753,913,1009]),G=new Set([105,217,233,281,361,473,489]);
let p=1;const out=[];
for(let k=0;k<128;k++){
 let R=[[],[]];for(let m=1;m<1024;m+=8){const z=p*m%1024;if(z%16===1)R[0].push([m,F.has(z)?(z%256===241?2:1):0]);
 else if(m<512)R[1].push([m,G.has(z%512)?(z%128===105?2:1):0]);}
 out.push(R.map(r=>opt(r).slice(0,2)));p=9*p%1024;
}

const expected=[[150,90],[154,90],[154,70],[138,70],[134,86],[134,86],[134,74],[150,74],[154,86],[154,86],[154,74],[138,74],[134,90],[138,90],[138,70],[150,70],[154,90],[150,90],[150,70],[134,70],[138,86],[138,86],[138,74],[154,74],[150,86],[150,86],[150,74],[134,74],[138,90],[134,90],[134,70],[154,70]];
for(let k=0;k<128;k++){
 if(String(out[k].map(x=>x[1]))!==String(expected[k%32])||
    String(out[k].map(x=>x[0]))!=="6,5")throw Error("rung "+k);
}

~~~
