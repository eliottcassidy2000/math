# Valuation-normalized determinant fingerprints: 32 pooled bits, 22 marked bits

Conditional on the 90-site equality layout. The [fixed binary suffix result](https://github.com/eliottcassidy2000/math/blob/0ec971460782dd894222c2bcd038a0fe9a687fbe/research/gauss-moore57-support90-exterior-gram-determinant-cycle-decoder.md) needs 134 bits for the pooled exterior determinant and 65 for a single named shore. These are still the sharp requirements for **ordinary residues**. A different read of the same exact determinant, preserving valuation before comparing residues, cuts the fixed record to **32 bits pooled and 22 bits for one shore**. This is a storage bound for a normalized determinant, not a guarantee of computing it with only those low input bits.

Write D=2^e u with u odd. The 102,928 possible pooled partitions have 65 distinct values of e. Conditioned on e, u modulo 2^26 identifies the pooled multiset, and u modulo 2^25 does not (six pairs collide). In a named shore, the 643 partitions have 33 possible e values and the sharp odd-part modulus is 2^17 (one collision at 2^16). Store the ordinal of e in the sorted finite table rather than its raw value; it takes seven bits pooled and six on one shore. The lowest odd-part bit is always one, leaving 25 or 16 bits respectively. The field widths are sharp when separately encoding the valuation and taking a uniform low-bit suffix of the odd part; optimal joint source coding is a different problem.

For the particular two 6-cycles versus a 12-cycle collision from the original ordinary suffix, the valuation alone distinguishes it: v₂(D₆)=10 and v₂(D₁₂)=18 for the local cycle factors. The collision at the *new* marked cutoff instead compares (7,12,26) with (8,8,29). If the pooled cycle count is supplied separately, the sharp odd-part modulus falls again, from 2^26 to 2^24. Computing that cycle count as an extra field is not a further compression of the 32-bit record.

The clock-versus-cokernel atlas suggested respecting the valuation before comparing the unit. Three separate archive mechanisms were considered: [marked dyadic clock Smith defects](https://github.com/eliottcassidy2000/math/commit/eed957ff3c94dde33acc5c89646b84591598d1fc) distinguish residue from integral depth; [adaptive Tate ramification](https://github.com/eliottcassidy2000/math/commit/d1ea2c9320675b4a779d45398998009ac781a1d3) suggests separating valuation strata before pricing information; [paired Tate functor blindness](https://github.com/eliottcassidy2000/math/commit/a019d0ba06904ac33ded523ecbb66a60706cef9f) cautions that normalized agreement does not automatically identify the object. The injectivity here is checked by exact cycle determinant arithmetic, not transferred from Tate theory or from a random-hash heuristic.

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
function normalize(d){let v=0;while(d%2n===0n){d/=2n;v++;}return [v,d];}
function bounds(s,filter,odd){
 const v=s.map(([L,d])=>{const [e,u]=normalize(d);return [L,e,odd?u:d,filter(L,e)]});
 function scan(k,verbose=false){
  const m=(1n<<BigInt(k))-1n,H=new Map, hits=[];
  for(const [L,e,d,f]of v){const key=f+'|'+(d&m);if(H.has(key)){if(!verbose)return false;hits.push([H.get(key),L]);}else H.set(key,L);}
  return verbose?hits:true;
 }
 let hi=odd?100:160,lo=0;
 while(hi-lo>1){const m=(hi+lo)>>1;if(scan(m))hi=m;else lo=m;}
 return [hi,scan(hi-1,true).slice(0,3), scan(hi-1,true).length];
}
const keyV=(L,v)=>v;
const keyVC=(L,v)=>v+','+L.length;
for(let i=0;i<2;i++){
 const S=datasets[i],named=i===0;
 if(S.length!==(named?643:102928))throw Error('size');
 if(new Set(S.map(([,D])=>normalize(D)[0])).size!==(named?33:65))throw Error('valuation table');
 const [k,ex,hits]=bounds(S,keyV,true);
 if(k!==(named?17:26)||hits!==(named?1:6))throw Error('normalization');
 if(named&&String(ex[0])!==String([[7,12,26],[8,8,29]]))throw Error('marked ambiguity');
 if(!named&&bounds(S,keyVC,true)[0]!==24)throw Error('count stratum');
}
if(normalize(D(6))[0]!==10||normalize(D(12))[0]!==18)throw Error('old collision');
```

This recovers cycle lengths, not the attachment graph, and does not decide Moore-57 existence.
