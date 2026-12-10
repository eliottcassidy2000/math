# Erdős #7: stochastic bank compression leaves five wide signatures

**Proved, restricted.** In the wide two-25 placement, a common bank ordered by its tail counts closes secondary signature 23, removing 24 pairs. This leaves **five original signatures 16, 17, 18, 22, 24, with 968 pairs**. A second exact calculation constrains the next pure-power addresses 625 and 343 before a larger CRT replay. The narrow placements, double-35 charts, and [Erdős #7](https://conjectures.io/problems/erdos7-erdos-7) remain open.

## Common bank by ordered weights, not entrywise minima

In [the six-signature chart](erdos7_wide_leaf_six_secondary_signatures_erdos_20261210.md), take the actual two exclusive-row banks in the order \(u,c,h,d,r\). In the first bank the componentwise lower mixture has entries 50, 96, 16 at indices 3, 4, 5 (zero-based), and zero elsewhere. The second bank has entries only at 3, 6 and 9. At index 9 its common count is 15 with a fixed higher-digit law. At indices 3 and 6 it has deterministic initial divisor counts 2 and 3 respectively. Across all six signatures the count of points of these two types together is at least 108, and the count of type 3 (index 6) is at least 58. Consequently the mixture with 50 counts at index 3, 58 at index 6 and 15 at index 9 is dominated **in tail counts** by every actual bank. This is stronger than the componentwise common bank, which would take only 49 at index 3.

For the justification, pair the 58 high-count atoms with actual high-count atoms first, then inject the 50 remaining atoms among whatever actual counts of the two types remain. Every matched initial count has only increased. Conditional on the preceding late-prime test depths (which are sampled independently of the initial modes), the state \(D\) is the initial count multiplied by a nonnegative factor. At a fixed allocation between the two rows the capped hinge saving is nondecreasing in \(D\): the full contribution is the positive part of an affine increasing function of \(D\) and the clipping term is its minimum with the allocated weight, which depends only on the later test depths and the row. Therefore the common lower bank gives a valid smaller saving pointwise for every allocation, and retains that direction after minimization. This comparison is for the exact probability laws; the replay is then separately rounded down on the common bank. No comparison of rounded state tables is needed.

The clipped numerators in units of \(10^{-24}\) are \(4723688560064798174063\) through 401 and \(4728684677597347401551\) through 433. The increment is \(4996117532549227488\). On signature 23 this makes the lower bound exceed the upper bound by more than \(14/10^7\) in absolute Haar mass, whereas cutoff 401 misses it. Use the same scalar refunds and the uniform pure refund \(1/147000\) from the [16-signature proof](erdos7_pure_tail_rectangle_and_scalar_credits_erdos_20261210.md). This is the only exclusion here.

## Two new pure addresses without a new late replay

On the physical post-875/1225 mask \(B_{ij}\), write \(d_i,e_j\) for degrees on the early 5 and 7 axes. Give the mod-625 class early row \(i\), and the mod-343 class early column \(j\). Maximize the **combined** pure-tail reward over residual choices. In units of \(1/5145000\), its exact maximum is
\[
 \max_{i',j'}\ \{168d_i+42d_{i'}+120e_j+20e_{j'}
       -24B_{ij}-4B_{ij'}-6B_{i'j}-B_{i'j'}\}.
 \tag{*}
\]
Indeed 625 spends \(4/5\) of the pure 5-axis budget, and 343 spends \(6/7\) of the pure 7-axis budget. Their remaining masses are at most \(1/2500\) and \(1/2058\) respectively. Moving each remaining budget to a simplex vertex gives the bound by the same bilinearity argument as before. Each vertex choice is realizable in the pure tail alone: deeper single-prime classes can all be disjoint from each other and from the first pure class if they lie in the same early prefix, by using a different next digit. A missing 625 or 343 may be included in the test by treating it as a zero-degree row or column; increasing either pure budget cannot lower its maximum. Thus any degree lower bound above zero forces actual use of the corresponding modulus.

At the weaker cutoff 401, let \(N\) denote the numerator in (*). In a cover, the stated cutoff and the unchanged scalar refund require \(N\) at least as large as in this table. The last three columns count surviving joint **visible** address choices over all pairs of previous cuts of the indicated signature, and give separate minimum degrees. These do not count choices of the two new higher digits inside an address or claim any extension exists. Using 401 in this table is just a conservative choice so it can share the same exact bank baseline.

| old signature | old pairs | minimum \(N\) | new address choices | min \(d_i\) | min \(e_j\) |
|---:|---:|---:|---:|---:|---:|
| 16 | 324 | 9654 | 22404 | 26 | 28 |
| 17 | 240 | 9738 | 19140 | 26 | 29 |
| 18 | 240 | 9015 | 24720 | 20 | 24 |
| 22 | 84 | 10058 | 4480 | 26 | 34 |
| 24 | 80 | 9738 | 4480 | 27 | 34 |

## Exact replay data

Use the usual `Clip.replay` in the [mixed mask script](erdos7_two_25s_mixed_mask_compression_erdos_20261210.md) with the last argument made by `calc` from the following two exclusive bank histograms:
~~~js
const banks="0,0,0,0,0,0,0,0,0,0,0,0;0,0,0,50,96,16,0,0,0,0,0,0;0,0,0,50,0,0,58,0,0,15,0,0";
const out=Clip.replay(Clip.table,300,330,0n,0n,true,433,tracked,3,calc(banks).slice(1));
if(out.total!==4728684677597347401551n)throw Error("saving");
~~~
For index 23 the deleted modes at 3–6 are \((9,0,0,2)\); the late upper scalar numerator is reduced by \(9c_3+2c_6\), where the \(c_j\)'s are the certified scalar refund numerators. Its smooth lower value is \(L(518)+1/6125+1/147000\). For the table, the margin at cutoff 401 with independent pure charges is reduced by changing the pure maximum from \(10430/5145000\) to \(N/5145000\) (this increases the smooth lower bound by their difference). Compare by exact cross multiplication. To reproduce the physical counts, generate the masks and original first-appearance keys from the [25-signature census](erdos7_eleven_atom_secondary_mixed_floor_erdos_20261210.md). For each physical mask with one of the table keys, loop over 50 rows \(i\) and 28 columns \(j\); count a pair precisely when (*) reaches the threshold. Identical rows or columns can be pooled by their incidence vectors, multiplying each passing pair by the product of the class sizes. Inner maximization can use one representative per class, since its value depends only on incidence.


~~~js
function sig(x){
 const v=[4,3,2,1].reduce(compress,x),seen=new Set(v),b=[[],[]];
 for(const i of v)if(!seen.has(i^1))b[i&1].push(i&~1);
 return [specs(compress(v,0)),...b.map(specs)].join(";");
}
const idx=new Map(), acc=new Map();
const required=new Map([[16,9654],[17,9738],[18,9015],[22,10058],[24,9738]]);
for(const a of A)for(const b of B){
 const t=[...a].filter(i=>b.has(i)).length;if(a.size+b.size-t<11)continue;
 const x=board.filter(i=>!a.has(i)&&!b.has(i)),key=sig(x);
 if(!idx.has(key))idx.set(key,idx.size);
 const id=idx.get(key), min=required.get(id);if(min==null)continue;
 const rows=Array.from({length:50},()=>[]),cols=Array.from({length:28},()=>[]), X=new Set(x);
 for(const i of x){rows[i%50].push(Math.floor(i/50));cols[Math.floor(i/50)].push(i%50);}
 function pool(A){
  const m=new Map;
  for(let i=0;i<A.length;i++){
   const k=A[i].join(",");
   if(m.has(k))m.get(k).n++;else m.set(k,{i,n:1,d:A[i].length});
  }
  return [...m.values()];
 }
 const P=pool(rows),Q=pool(cols),hit=(i,j)=>X.has(i.i+50*j.i)?1:0;
 const rec=acc.get(id)??[0,0,100,100];rec[0]++;
 for(const i of P)for(const j of Q){
  let z=0;
  for(const r of P)for(const s of Q)
   z=Math.max(z,42*r.d+20*s.d-4*hit(i,s)-6*hit(r,j)-hit(r,s));
  if(168*i.d+120*j.d-24*hit(i,j)+z<min)continue;
  rec[1]+=i.n*j.n;rec[2]=Math.min(rec[2],i.d);rec[3]=Math.min(rec[3],j.d);
 }
 acc.set(id,rec);
}
const out=[...acc].sort((a,b)=>a[0]-b[0]).map(([i,z])=>[i,...z].join(",")).join(";");
if(out!=="16,324,22404,26,28;17,240,19140,26,29;18,240,24720,20,24;22,84,4480,26,34;24,80,4480,27,34")
 throw Error("address counts");
~~~
