# In the fixed-offset Rule 126 error envelope, later spare reads buy no improvement

The [one-spare classification](https://github.com/eliottcassidy2000/math/blob/70872446d564dcce500d27fd0cb4dfcd59f2093f/research/rule126-optimal-one-spare-read-all-outliers.md) reduces the leading error constant by adding a read to the sharp recovery budget. **No further read reduces that leading constant**, for any fixed number \(e\ge1\) of arbitrary outliers and any finite fixed-offset bank size \(m\ge 2e+4\).

Use the same limiting objective: a set of size \(m-2e\) of shared good reads contributes the least three-point Lagrange cost \(G(i,j,k)\) among its triples; take the largest such contribution. \(G\) has envelope weights \(r^{\text{offset}}\), with \(1.63203<r<1.63205\). The optimal cost stays \(r^{2e-2}G(8,3,2)\). This is a fixed-offset envelope result; it does not assert a lower bound for the actual Rule 126 errors or for a depth-dependent design with offsets escaping while sampling depth tends to infinity.

## Complete one-outlier classification

Normalize the youngest offset to zero. Call offsets 0 through 12 near and offsets 13 or more far. Every optimizer has a near part containing the same core \(\{0,1,2,3,8\}\). The allowed extras in the near part are from \(\{4,5,6,7,9,10,11,12\}\), as follows:

- One extra: any of \(5,6,7,9,10,11\).
- Two extras: any pair except \(\{4,12\}\).
- Three or more extras: every subset of that size.

After selecting a near part from this list, add *any* distinct far offsets to fill the requested bank size. In particular with seven reads there are 27 optimal all-near banks, and also the six one-spare seeds with an arbitrary far read appended.

**Why far offsets cannot help.** Every interpolation triple containing a far offset \(s\) costs at least \(r^s/s^2\), already strictly greater than \(G(8,3,2)\) at \(s=13\) and increasing thereafter. If a bank has at most four near offsets, delete up to two near reads so that a shared set has no all-near triple. If it has five near offsets, delete two so that the remaining near triple has the cost of the worst triple in that five-bank, at least the [sharp five-read constant](https://github.com/eliottcassidy2000/math/blob/72fbc363af5bffaa40b1e0b35e212af04ed04822/research/rule126-one-outlier-optimal-five-depth-bank.md), strictly greater than \(G(8,3,2)\). If it has \(q\ge6\) near offsets, a shared set consists of at least \(q-2\) near reads. All subsets of \(q-2\) near reads can occur with every far read. Therefore no far read alters whether the near bank attains the desired envelope. Exact rational comparisons of all near banks at the two endpoints of the displayed interval give the list above. For each winner the only active interpolation triple is \((8,3,2)\); there is a strict upper or lower comparison for alternatives as appropriate. The finite counts by near size \(6,\ldots,13\) are \(6,27,56,70,56,28,8,1\).

## Prepend for further outliers

For fixed shared size \(p=m-2e\ge4\), delete the deepest offset zero and translate its tail by the smallest remaining offset. Considering shared sets entirely in the tail proves that the best cost with one further read is at least \(r\) times the previous optimum at the same shared size, and equality requires that translation to be exactly one. Conversely shift an optimum by one and prepend zero. An additional shared set containing 0 but not 1 is compared with its old counterpart obtained by replacing 0 with 1. If it contains 0 and 1 but not 2, compare with the counterpart replacing those two by 1 and 2. In these comparisons \(G\) increases when the smallest coordinate increases; for a triple using both low points one also has \(G(i,1,0)<G(i,2,1)\) for \(i\ge3\), term by term. If the new set already contains \(0,1,2\), that triple costs less than \(rG(8,3,2)\). Thus no new shared set raises the optimum. Two such steps add one outlier and maintain the shared size. Iterating classifies all optimal fixed banks: shift a one-outlier bank by \(2e-2\), then prepend \(0,\ldots,2e-3\).

This is an envelope calculation for the public Rule 126 contact-profile comparison. It leaves the Rule 30 prize questions unchanged.

```js
const D=100000n,L=163203n,U=163205n;
function z([i,j,k],r){i=BigInt(i);j=BigInt(j);k=BigInt(k);let a=i-j,b=j-k,c=i-k;
 return [b*r**i+a*r**k*D**(i-k)+c*r**j*D**(i-j),a*b*c*D**i];}
const gt=(x,y)=>x[0]*y[1]>y[0]*x[1];
const low=z([8,3,2],L),up=z([8,3,2],U),K="8,3,2";
const choose=(a,k)=>k===0?[[]]:a.flatMap((x,i)=>choose(a.slice(i+1),k-1).map(y=>[x,...y]));

const UPPER=new Map(),LOWER=new Map();
for(const t of choose(Array.from({length:13},(_,i)=>12-i),3)){
 UPPER.set(t.join(),gt(low,z(t,U)));
 LOWER.set(t.join(),gt(z(t,L),up));
}
for(let m=6;m<=13;m++){
 const good=new Set();
 for(const a of choose(Array.from({length:12},(_,i)=>12-i),m-1)){
  const bank=[...a,0];let bad=false,tight=false,upper=true;
  for(let S of choose(bank,m-2)){
   const T=choose(S,3).map(t=>t.join());
   if(T.every(t=>LOWER.get(t))){bad=true;break;}
   if(T.includes(K)&&T.every(t=>t===K||LOWER.get(t)))tight=true;
   if(!T.some(t=>t===K||UPPER.get(t)))upper=false;
  }
  if(bad)continue;
  if(!tight||!upper)throw Error(bank);
  good.add(bank.join());
 }
 const pool=[12,11,10,9,7,6,5,4];
 const base=[[5],[6],[7],[9],[10],[11]];
 const many=m===6?base:choose(pool,m-5).filter(q=>m!==7||q.join()!=="12,4");
 const exp=new Set(many.map(q=>[...q,8,3,2,1,0].sort((a,b)=>b-a).join()));
 if(good.size!==exp.size||[...good].some(x=>!exp.has(x)))throw Error([m,good.size,exp.size]);
 console.log(m,good.size);
}
if(!gt([L**13n,169n*D**13n],up))throw Error("cutoff");
```
