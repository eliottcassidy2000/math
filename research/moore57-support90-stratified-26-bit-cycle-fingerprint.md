# Valuation-stratified determinant records: 26 pooled bits and 14 for one marked sign

This shrinks the [32-bit pooled and 22-bit marked record](https://github.com/eliottcassidy2000/math/blob/6adeb37990ce6966c11705cf811b607704729298/research/moore57-support90-normalized-determinant-32-bit-cycle-fingerprint.md) without storing a cycle partition as an arbitrary dictionary rank. Keep a valuation tag and a low-bit suffix of the normalized determinant, but the suffix width may depend on the tag. It is a record for an exact input determinant, not a cheaper low-precision determinant computation.

For any prescribed valuation-prime set containing 2, normalize D by removing all its powers at those primes. Group the allowed determinants by their valuation tuple v. In a group with more than one candidate, let k_v be the smallest k for which the odd units are distinct modulo 2^(k+1). Use k_v=0 for singleton groups. The always-one low bit is omitted. A prefix tag for v is followed by its k_v low varying bits.

The sharp fixed record length in this **prefix-tag plus class-dependent raw suffix** format is
```
B = ceil(log₂(sum_v 2^k_v)).
```
Each tag must leave at least k_v bits below it, so tag lengths are at most B−k_v. Kraft's inequality gives the lower bound. Conversely choose prefix tag lengths exactly B−k_v; the inequality supplies a prefix code, and the resulting records all have length B. Equivalently allocate disjoint aligned binary blocks of sizes 2^k_v. The decoder need not know the valuation before reading the record: it first decodes its tag. This is not optimality among arbitrary enumerative codes.

Exact census yields:

| Valuations | Pooled total block capacity | Pooled bits | One-shore capacity | One-shore bits |
|---|---:|---:|---:|---:|
| 2 only | 452,955,443 | 29 | 193,795 | 18 |
| 2, 3, and 5 | 39,911,961 | **26** | 10,339 | **14** |

The second line uses the unit after division by all three valuation powers; it is not just another tag on the old odd-part suffix. These are sharp for each stated set of primes and format, not over all possible extra reads. The pooled and named-shore census sizes remain 102,928 and 643 respectively. All statements are conditional on the Moore-57 equality layout.

## Exact replay

```js
function seq(t){let R=[2n,BigInt(t)];while(R.length<=45)R.push(BigInt(t)*R.at(-1)-R.at(-2));return R;}
const a=seq(7),b=seq(8),D=l=>(a[l]-2n)*(b[l]-(l%2?-2n:2n));
const bank=[];
function rec(s,lo,L,P){if(s===0){bank.push([L,P]);return;}for(let l=lo;l<=s;l++)if(l===s||s-l>=l)rec(s-l,l,[...L,l],P*D(l));}
rec(45,5,[],1n);
const bm=new Map;
for(let i=0;i<bank.length;i++)for(let j=i;j<bank.length;j++){
 const [L,P]=bank[i], [M,Q]=bank[j], A=[...L,...M].sort((a,b)=>a-b),k=A.join(',');
 if(!bm.has(k))bm.set(k,[A,14n*P*Q/5n]);
}
const datasets=[bank.map(([L,P])=>[L,19n*P/10n]),[...bm.values()]];

const expected=[[193795,10339],[452955443,39911961]];
for(let i=0;i<2;i++)for(let j=0;j<2;j++){
 const groups=new Map();
 for(const [,D] of datasets[i]){
   let d=D,key="";
   for(const p of (j?[2n,3n,5n]:[2n])){
     let v=0;while(d%p===0n){d/=p;v++;}
     key+=v+",";
   }
   if(!groups.has(key))groups.set(key,[]);
   groups.get(key).push(d);
 }
 let total=0;
 for(const units of groups.values()){
   let k=0;
   for(;;k++){
     const mod=1n<<BigInt(k+1);
     if(new Set(units.map(x=>x%mod)).size===units.length)break;
   }
   total+=2**k;
 }
 if(total!==expected[i][j])throw Error([i,j,total]);
}
```
