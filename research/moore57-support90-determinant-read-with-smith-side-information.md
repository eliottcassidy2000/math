# Smith side information reduces the determinant precision for Moore-57 cycle recovery

**Conditional on the 90-site equality layout.** Use [Gauss's sharp determinant-only decoder](https://github.com/eliottcassidy2000/math/blob/0ec971460782dd894222c2bcd038a0fe9a687fbe/research/gauss-moore57-support90-exterior-gram-determinant-cycle-decoder.md) and [the joint Smith invariant](https://github.com/eliottcassidy2000/math/blob/c121752981be87b7ad191652b3d4388eb9f71827/research/moore57-support90-joint-exterior-gram-smith-at-two-and-seven.md). The numbers below are determinant precision **conditional on also being given the specified side information**, not total communication costs or a reconstruction of the actual packet edges.

Gauss's last collisions swap two 6-cycles for a 12-cycle. The full exterior incidence Gram has four positive 2-primary exponents per 6-cycle and four for a 12-cycle, prior to its invariant constant correction. Thus the two 6-cycles versus the single 12-cycle differ by four in mod-two nullity (the joint correction is independent of this swap). The same works for the single sign restriction, where the one constant factor 50 is replaced by 95. The 7-primary lists for this swap agree: two 6-cycles contribute four valuation-one exponents, as does the 12-cycle by the two distinct divisors 3 and 4.

## Sharp determinant precision with side information

```
side information              one marked sign      pooled
none                            65                 134
mod-two rank                    61                 132
complete 2-primary Smith list   54                 125
complete 2- and 7-lists         54                 125
```
Thus the 7-primary list is genuinely new as a fingerprint, but it does not shorten this particular exact worst-case determinant tariff after the full dyadic list is given. The first marked-sign collision left one digit below 54 is (5,5,5,6,6,6,6,6) versus (5,6,6,6,6,6,10), and it survives even the dyadic and septimal lists together. All minima are exhaustive over the same 643 partitions and 102,928 pooled partitions as Gauss. They do not require that those extremizers are actual cycle lists in a Moore graph.

To verify, group by the corresponding side information and test determinant residues within each group. Constants may be omitted in the grouping key since their contributions are fixed. On one bank the 2-primary correction deletes one exponent 1 (constant 95 replaces 50) and the 7-primary correction is empty. On two banks the constant correction removes two exponent-1 slots and adds one exponent-3 at 2, and adds one exponent-1 at 7. In particular using the size of each pre-correction list instead of rank induces exactly the same groups.

```js
function seq(t){let R=[2n,BigInt(t)];while(R.length<=45)R.push(BigInt(t)*R.at(-1)-R.at(-2));return R;}
const a=seq(7),b=seq(8),D=l=>(a[l]-2n)*(b[l]-(l%2?-2n:2n));
const bank=[];
function rec(s,lo,L,P){if(s===0){bank.push([L,P]);return;}for(let l=lo;l<=s;l++)if(l===s||s-l>=l)rec(s-l,l,[...L,l],P*D(l));}
rec(45,5,[],1n);

const v=(n,p)=>{let k=0;while(n%p===0){n/=p;k++}return k};
function key(L,mode){
 const p=[],q=[];
 for(const l of L){
  if(l%2)p.push(1);else if(l%4)p.push(1,1);else p.push(v(l,2)+2,v(l,2)+2);
  if(l%3===0)p.push(v(l,2)+3,v(l,2)+3);
  for(const k of [3,4])if(l%k===0)q.push(v(l,7)+1,v(l,7)+1);
 }
 return mode===0?p.length:p.sort().join(",")+(mode===2?"|"+q.sort().join(","):"");
}
const B=new Map; const C=new Map(bank.map(([L,P])=>[L.join(","),[L,19n*P/10n]]));
for(let i=0;i<bank.length;i++)for(let j=i;j<bank.length;j++){
 const [L,P]=bank[i], [M,Q]=bank[j], all=[...L,...M].sort((a,b)=>a-b),k=all.join(',');
 if(!B.has(k))B.set(k,[all,14n*P*Q/5n]);
}
function first(items,upper,mode){
 const mapped=[...items].map(([name,[L,d]])=>[name,d,key(L,mode)]);
 function test(k,want=false){
   const mod=1n<<BigInt(k), mask=mod-1n, m=new Map;
   for(const [name,d,r] of mapped){
    const z=(d&mask).toString()+"~"+r;
    if(m.has(z))return want?[m.get(z),name,r]:false; m.set(z,name);
   }
   return true;
 }
 let l=0,r=upper;while(l<r){const x=(l+r)>>1;if(test(x))r=x;else l=x+1;}
 return {bits:l,last:test(l-1,true)};
}
return {n:C.size,N:B.size,result:[0,1,2].map(mode=>[first(C,65,mode),first(B,134,mode)])};
```
