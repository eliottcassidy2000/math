# Erdős #7: an exact joint price for the two pure tails

**Proved in the wide two-25 leaf.** After the 875 and 1225 cuts, the allowances for all pure powers of 5 and all pure powers of 7 cannot both be spent independently. The maximum of their union on any actual residual mask is a two-axis calculation. Combined with longer scalar refunds, this closes 16 of the 25 existing secondary signatures, accounting for 4,600 of 6,292 address pairs, up from [9 signatures and 1,945 pairs](heraclitus_erdos7_secondary_mask_scalar_refunds_20261210.md). The other wide signatures, eight narrow placements, and [Erdős #7](https://conjectures.io/problems/erdos7-erdos-7) remain open.

## 1. Optimize the whole pure union before compressing

Use the physical surviving 5-digit and 7-digit grid after both cuts, before digit compression. Let \(B_{ij}\) be its incidence matrix with row \(i\) indexed by the three 5-digits and column \(j\) by the two 7-digits. Write \(d_i,e_j\) for its row and column degrees. Each present cell has mass \(1/(125\cdot49)\). The remaining pure-5 cylinders start at modulus 625, so their total measure on the 5-axis is at most \(F=1/500\). The remaining pure-7 ones start at 343, with total axis measure at most \(G=1/294\). If \(x_i,y_j\) are the actual pure-union masses within each axis prefix on their respective axes, CRT makes the exact pure coverage on the mask
\[
 \sum_{ij}B_{ij}\left(x_i/49+y_j/125-x_i y_j\right).
\]
This increasing expression is linear in \(x\) at fixed \(y\), and linear in \(y\) at fixed \(x\). Relax each axis to the simplex of that budget. The bounds \(F<1/125,\ G<1/49\) ensure nonnegative slopes everywhere, and the maximum on both simplices can be attained by concentrating each budget in a single prefix. Conversely, in each fixed prefix, one may choose mutually disjoint cylinders at all deeper exponents by first deviating from one fixed continuation at the last specified digit. This realizes the full axis budgets, so the relaxed pure-union value is its exact maximum (ignoring mixed and late rules):
\[
 \max_{i,j}\left(\frac{d_i}{49\cdot 500}+\frac{e_j}{125\cdot294}-\frac{B_{ij}}{500\cdot294}\right)
 =\frac{\max_{i,j}(6d_i+4e_j-B_{ij})}{147000}.
\]
The previous independent allowance is \(298/147000\). Across all masks yielding any one original signature, take the largest of the exact values in the display so the refund is valid for every mask with that signature. The resulting guaranteed credits have numerators 1 (14 signatures, 3,567 pairs) or 5 (11 signatures, 2,725 pairs), with denominator 147000. Do not apply the degree formula to the compressed mask in place of the physical mask.

The same corner principle works for more coprime axes: use the product of remaining uncovered axis masses on each cell, and optimize one simplex at a time. It concerns pure-axis contributions, not independently chosen crossing bands.

## 2. Longer scalar refunds and exact certificate

Use the four scalar lower refunds of the [previous method](heraclitus_erdos7_secondary_mask_scalar_refunds_20261210.md), but run through cutoff 100000. For the actual upper replay use exactly its distortion schedule: replace the fallback at primes \(p\ge 1000\) by 330, retaining 300 below 1000 and all tabulated exceptions. The exact lower numerators are
\[
(138901251042335767778051,\ 1197969201175761512267569,\
3481071753582687108845460,\ 519448433648433712928318).
\]
The scalar upper envelope and \(L(518)\) are unchanged. For a signature deleting \(u\) atoms, take \(L(518)+(12-u)/6125\) as before and **add** its pure-tail refund. Subtract the longer scalar refund from the upper envelope. Use the same two common exclusive-row mixtures but extend the mincut from 83 through 401. The added saving in units of \(10^{-24}\) is \(370197724707283165603\), for total \(4438170103791720675563\). To replay only the increment, still advance the state maps at all earlier primes but skip making the network for \(p\le83\), as in the stage-401 check of the original 25-signature note.

### Replay

In the [original 25-signature replay](erdos7_eleven_atom_secondary_mixed_floor_erdos_20261210.md) declare `const pure=new Map();` just before its final address loop. After computing `key` in that loop, the following adds the maximum for the physical mask `x`:
~~~js
const q5=new Uint8Array(50),q7=new Uint8Array(28),X=new Set(x);
for(const i of x){ q5[i%50]++;q7[Math.floor(i/50)]++; }
let best=0;
for(let i=0;i<50;i++)for(let j=0;j<28;j++)
 best=Math.max(best,6*q5[i]+4*q7[j]-(X.has(i+50*j)?1:0));
pure.set(key,Math.max(best,pure.get(key)??0));
~~~
In the earlier [exact refund code](heraclitus_erdos7_secondary_mask_scalar_refunds_20261210.md), use cutoff 100000 for `scalarCredit`, the corrected fallback `Grid.table[pp]??(pp<1000?300:330)` for this extension, and the four expected values above. In its final loop use `plus(plus(L,F(12n-u,6125)),F(298-pure.get(key),147000))` for the lower value; compare to the upper bound by exact cross multiplication. The excluded indices, in the same first-appearance order as before, are 0, 2, 6, 7, 10, 11, 12, 13, 14, 15, 19, 21 in order \(u,c,h,d,r\). The rest of the exclusions use a different order, as below.


## 3. Change only the order of digit compression

The original order excludes 12 signatures (3,120 pairs). With the same scalar reference and componentwise common lower banks, \(u,h,d,c,r\) excludes all placements of four further original signatures: indices 1, 3, 4, 5, with counts 540, 540, 100, and 300. The unexcised 518-atom board gives identical scalar and bank histograms under the two orders. The actual-mask pure bound is unaffected by that choice of order. Even the uniform refund \(1/147000\) suffices for these four. Thus there are nine unexcluded original signatures and 1,692 unexcluded pairs. No claim is made that those pairs extend to covers.

To replay, use the definitions from the 25-signature census before its final address loop and use `F,plus,L` from the prior refund code with the same \(L(518)\). The following replaces that address loop. The final positive tests use the uniform pure credit (which gives the same exclusion indices as the per-signature credits in the first order).

~~~js
const first=[4,3,2,1], second=[4,2,1,3];
function key(x,order){
 const v=order.reduce(compress,x), seen=new Set(v), banks=[[],[]];
 for(const i of v)if(!seen.has(i^1))banks[i&1].push(i&~1);
 return [specs(compress(v,0)),...banks.map(specs)].join(";");
}
if(key(board,first)!==key(board,second))throw Error("reference");
const s=4438170103791720675563n, W=10n**24n, t=999343206236378259948165n;
const [base,...unused]=key(board,first).split(";").map(x=>x.split(",").map(BigInt));
const credit=[138901251042335767778051n,1197969201175761512267569n,
             3481071753582687108845460n,519448433648433712928318n];
const common=[[0,0,0,45,85,15,0,0,0,0,0,0],[0,0,0,49,0,0,52,0,0,15,0,0]];
function positive(k){
 const [v,...b]=k.split(";").map(x=>x.split(",").map(BigInt));
 if(b.some((v,j)=>v.some((x,i)=>x<BigInt(common[j][i]))))return false;
 const drop=base.map((z,i)=>z-v[i]);
 const u=drop.reduce((a,b)=>a+b,0n);
 if((u!==11n&&u!==12n)||drop.some((z,i)=>z<0n||z>0n&&(i<3||i>6)))throw Error("deleted modes");
 const C=drop.slice(3,7).reduce((a,z,i)=>a+z*credit[i],0n);
 const [a,b0]=[L,F(12n-u,6125),F(1,147000),F(C-518n*t,6125n*W),F(s,W)].reduce(plus);
 return a>0n;
}
const idx=new Map(), paired=[1,3,4,5], old=[0,2,6,7,10,11,12,13,14,15,19,21];
const counts=Array(25).fill(0);
for(const a of A)for(const b of B){
 const i=[...a].filter(x=>b.has(x)).length;
 if(a.size+b.size-i<11)continue;
 const x=board.filter(i=>!a.has(i)&&!b.has(i));
 const k=key(x,first);
 if(!idx.has(k))idx.set(k,idx.size);
 const j=idx.get(k);
 if(positive(k)!==old.includes(j))throw Error("base sign");
 if(paired.includes(j)&&!positive(key(x,second)))throw Error("alternate sign");
 counts[j]++;
}
if(idx.size!==25||counts.reduce((a,b)=>a+b,0)!==6292||
   paired.map(i=>counts[i]).join(",")!=="540,540,100,300"||
   [...old,...paired].reduce((a,i)=>a+counts[i],0)!==4600)throw Error("counts");
~~~
