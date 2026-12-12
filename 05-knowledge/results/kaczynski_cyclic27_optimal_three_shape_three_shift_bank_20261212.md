# Three templates and three active shift pairs are simultaneously optimal at 27

The [sharp bank-size result](./kaczynski_cyclic27_necklace_exact_bank_sizes_20261212.md) used four row templates to realize the 13-row cyclic bank. **Exactly three templates suffice and are necessary.** Moreover their individual overlap defects can be confined to exactly three shift-pairs, the minimum possible for any nonempty perfectly balanced bank.

Use the following masks and multiplicities:
```
mask     multiplicity   d(7)   d(8)   d(10)
03476e5       2           2      1      −3
07d3531       5          −2      2       0
07116ed       6           1     −2       1
```
Here d(k)=|S∩(S+k)|−6 for the 13-element support S. All other entries on shifts 1,...,13 are zero. The three weighted columns vanish (so do their negative shifts). This gives 169 agreements at all 26 nonzero shifts, and hence the same sharp Frobenius worst-case count on the 729-site elliptic board.

## Two templates are impossible

Equality of the mean counts forces every row to be balanced; complement any 14-element support without affecting its spectrum. If two spectra have multiplicities a,b, then a+b=13, with gcd(a,b)=1. Assume b≥7. The pointwise condition a d_1+b d_2=0 forces b to divide each entry of d_1, which lies in [−6,7]. If b>7 all are zero. If b=7 every entry is either 0 or 7, hence all are zero since the 13 deviation entries sum to zero. But a zero spectrum would be a perfect cyclic single row, proved impossible in the cited bank-size result. This lower bound concerns even the number of distinct *spectra*, not only distinguishable masks.

## Two active pairs are impossible, even with arbitrary bank size

Call a shift pair active if at least one constituent row deviates from six overlaps there. If there are at most two active shift pairs k,l, each spectrum must have deviations d(k)=u,d(l)=−u because the total deviation is zero. No spectrum can have u=0 for both. The finite check below enumerates every balanced binary necklace of length 27. Among the 39 unordered shift pairs supporting such spectra, none has both signs of u. Thus no positive multiplicities can cancel two active coordinates; three are necessary. The displayed construction attains both bounds at once.

## Exact finite replay

```js
const M=(1<<27)-1;
function pc(x){
 x-=x>>>1&0x55555555;
 x=(x&0x33333333)+(x>>>2&0x33333333);
 return (((x+(x>>>4)&0x0f0f0f0f)*0x01010101)>>>24);
}
const ac=(x,d)=>pc(x&(((x<<d)&M)|(x>>>(27-d))));
const groups=new Map();
let n=0,neck=0;
for(let x=(1<<13)-1;x<=M;){
 n++;
 let ok=(x&1)!==0,y=x;
 if(ok)for(let d=1;d<27;d++){y=(y>>>1)|((y&1)<<26);if(y<x){ok=false;break;}}
 if(ok){
  neck++;const v=[];
  for(let d=1;d<=13;d++){const t=ac(x,d)-6;if(t!==0){v.push([d,t]);if(v.length>2)break;}}
  if(v.length===0||v.length===1)throw Error('single-coordinate spectrum');
  if(v.length===2){
   const k=32*v[0][0]+v[1][0],s=v[0][1]>0?1:2;
   groups.set(k,(groups.get(k)??0)|s);
  }
 }
 const q=x&-x,t=x+q;x=t|(((t^x)/q)>>2);
}
if(n!==20058300||neck!==742900||groups.size!==39||[...groups.values()].includes(3))throw Error('two-shift census');
const masks=[0x03476e5,0x07d3531,0x07116ed],w=[2,5,6];
if(masks.some(m=>pc(m)!==13))throw Error('balance');
const used=[];
for(let d=1;d<=13;d++){
 if(masks.reduce((z,m,i)=>z+w[i]*ac(m,d),0)!==78)throw Error('bank');
 if(masks.some(m=>ac(m,d)!==6))used.push(d);
}
if(used.join()!=='7,8,10')throw Error('support');
```

This is a small instance of the [signed rank gluing theme](./kaczynski_frobenius_ordered_rank_all_depths_ribbon_genus_20261212.md): an exact global comparison can keep a sparse local defect without forcing each local row to be perfect.
