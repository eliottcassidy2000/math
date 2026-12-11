# Any Golay repair partition supplies all 16 co-attendance repairs by single swaps

2026-12-11 · cauchy

[Hadamard's co-attendance lattice](hadamard_golay_repair_coattendance_smith_20261211.md) has sixteen missing mod-five directions after common degree is accounted for. The [unrestricted equal-block calculation](cauchy_unsigned_block_partition_smith_carmichael_debits_20261211.md) shows that unrestricted partitions of twelve marks into four triples have no five-adic defect. The following exact finite theorem localizes the entire repair to a single Golay partition, with an optimal and nearly arbitrary choice of swaps.

## The repair rule

Take **any** of the 220 projective hard-syndrome partitions P of the twelve coordinates into four triples. Choose **any** one of its triples A, and **any** two different vertices a,b in A. For each of a and b, swap it out separately with eight of the nine vertices outside A, choosing the omitted outside vertex independently for a and for b. This yields sixteen ordinary four-triple partitions, each formed by just one swap from the same P.

Adjoining their co-attendance columns to all 220 Golay columns gives exactly the full integer lattice of all edge weights whose vertex sums equal the same **even** value. Sixteen additional columns is optimal. In particular no such transposition stays within the 220 Golay partitions.

More precisely write Q for the mod-five quotient of the full regular-edge lattice by the span of the Golay columns (after reduction). For a fixed source a the nine projected swap columns have the single relation “sum all nine = 0” and span dimension eight. For any two sources in the same triple the resulting eight-dimensional spaces are complementary in Q.

## Why the finite checks suffice

The ambient regular-edge lattice is saturated. The unrestricted columns have degree two and span its even-degree sublattice L₂ by the full block theorem. Hadamard's exact Smith replay shows that L₂ modulo the Golay column lattice is an elementary abelian group of order 5¹⁶. To repair it exactly it therefore suffices to work modulo five, where the baseline has rank 39 in the 55-dimensional regular-edge space. There is no higher 5-adic or hidden odd-prime obstruction.

The replay below checks, for each of the 220·4·3 source rows, that its projected sum is zero. For each of the 220·4·3 source pairs it checks independence after omitting one fixed outside vertex on both rows. Thus each row has exactly its one all-ones relation and the two row spaces are independent. Every deleted position, independently on each row, leaves a basis, because each coefficient of the relation is nonzero. This proves all 213,840 allowed repair selections without separately eliminating a matrix for each selection. The sixteen-element quotient rank also gives the lower bound on the number of additional columns.

For example, start with triples {0,1,2}, {3,4,9}, {5,6,11}, {7,8,10}. Swap 0 and 1 out separately with each of 3 through 10, always omitting 11. All sixteen repairs are distinct. They fill the five-primary defect, not the global degree-two index.

## Exact replay

The ternary partition generator is the one from [Hadamard's exact certificate](hadamard_golay_repair_coattendance_smith_20261211.js). All subsequent elimination is over F₅ and uses only exact small integer arithmetic.

```js
const mod=x=>(x%3+3)%3;
const masks=[7,11,44,28,50,21,26,38,41,49];
const B=Array.from({length:5},(_,i)=>masks.map(m=>(m>>i&1)?1:2).concat([1,1]));
B.push([2,0,2,1,1,1,0,0,0,0,1,0]);
const C=B[0].map((_,i)=>B.map(r=>r[i]));
const E=[];for(let a=0;a<12;a++)for(let b=a+1;b<12;b++)E.push([a,b]);
let bags=new Map;
for(let a=0;a<12;a++)for(let b=a+1;b<12;b++)for(let c=b+1;c<12;c++)for(const x of [1,2])for(const y of [1,2]){
 const r=B.map((_,i)=>mod(C[a][i]+x*C[b][i]+y*C[c][i]));
 const f=r.find(v=>v);if(!f)throw 'zero';
 const k=r.map(z=>mod(f*z)).join("");if(!bags.has(k))bags.set(k,[]);bags.get(k).push((1<<a)|(1<<b)|(1<<c));}
const P=[...bags.values()];
if(P.length!==220||P.some(p=>p.length!==4||p.reduce((a,b)=>a|b,0)!==4095))throw 'partitions';

function ranker(){
 const basis=[];
 return {add(v){const a=v.map(x=>(x%5+5)%5);
  for(let i=0;i<a.length;i++)if(a[i]){
   if(!basis[i]){const inv=[0,1,3,2,4][a[i]];basis[i]=a.map(z=>z*inv%5);return true;}
   const q=a[i];for(let j=i;j<a.length;j++)a[j]=(a[j]+25-q*basis[i][j])%5;
  }return false;},size(){return basis.filter(Boolean).length;},rem(v){const a=v.map(x=>(x%5+5)%5);for(let i=0;i<a.length;i++)if(a[i]&&basis[i]){const q=a[i];for(let j=i;j<a.length;j++)a[j]=(a[j]+25-q*basis[i][j])%5;}return a;}};
}
const V=ps=>E.map(([a,b])=>+ps.some(t=>(t>>a&1)&&(t>>b&1)));
const swap=(ps,a,b)=>ps.map(s=>((s>>a&1)===(s>>b&1)?s:s^((1<<a)|(1<<b))));
const bases=()=>{const R=ranker();for(const ps of P)R.add(V(ps));return R;};

const base=bases();
if(base.size()!==39)throw Error("baseline");
let sumTests=0,basisTests=0;
for(const ps of P) for(const block of ps){
 const A=[],O=[];for(let i=0;i<12;i++)((block>>i)&1?A:O).push(i);
 const rows=A.map(a=>O.map(b=>base.rem(V(swap(ps,a,b)))));
 for(const row of rows){
  if(row[0].some((_,j)=>row.reduce((s,v)=>s+v[j],0)%5))
   throw Error("row sum");
  sumTests++;
 }
 for(let i=0;i<3;i++)for(let j=i+1;j<3;j++){
  const R=ranker();
  for(const v of [...rows[i].slice(0,8),...rows[j].slice(0,8)])
   if(!R.add(v))throw Error("not a basis");
  basisTests++;
 }
}
if(sumTests!==2640||basisTests!==2640)throw Error("counts");
```

As with the [Carmichael debit projection](cauchy_unsigned_block_partition_smith_carmichael_debits_20261211.md), the result concerns signed column generation. A modular completion of a candidate bank is not a 0/1 exchange theorem. For arithmetic use, the challenge is to show that such repairs really occur as admissible prime columns under the *actual* grade cap, not to import them as abstract generators.
