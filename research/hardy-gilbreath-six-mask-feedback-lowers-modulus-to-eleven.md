# Feedback lowers the six-mask modulus from 17 to 11

For the [five- and six-bit prepared-mask model](https://github.com/eliottcassidy2000/math/blob/480ed2d82f9bccdc66dc01cdc506def749c4eadc/research/hardy-gilbreath-five-six-mask-modulus-thresholds.md), allow adaptive address/guard selection and one arbitrary erroneous residue report. In four queries the least modulus is **11 for both five and six bits**. Thus the five-bit fixed/adaptive minima coincide; for six bits the fixed minimum 17 strictly exceeds the adaptive minimum 11. Three-query thresholds are unchanged by feedback: a noninjective first query has a truthful branch with two masks that have not spent their lie, and two remaining queries cannot distinguish them.

In the six-bit optimal protocol the first prepared report is address 17, guard mask 31; the sixth bit is not guarded into the first report. Subsequent queries depend on the answer. The replay verifies all 2,624 combinations of true mask and one arbitrary changed residue (or none), and excludes every smaller modulus. The same test verifies 1,312 cases for five bits.

## Finite decision argument

Store bitsets C and E for masks compatible without and with their one allowed lie already used. A genuine answer fiber B sends them to C∩B and (E∩B) union (C\B). The usual transcript-packing and two-clean-at-depth-two obstructions are proved in the [four-mask feedback note](https://github.com/eliottcassidy2000/abstract-structures/blob/c80b12b6a7ee8e70289ac230e46649bd02026eb0/research/gilbreath-four-mask-adaptive-modulus-thresholds.md). In particular, to succeed in four queries the first two truthful answers must separate every pair of masks, so m²≥2^d. This cuts the lower audit to moduli 6 through 10 for five bits and 8 through 10 for six. The replay allows repeated reads and arbitrary alphabet symbols, even when a symbol has an empty genuine fiber. Constant partitions can be omitted since an adversary can always return their known answer; duplicate partitions differ only by branch labels.

```js
function audit(d,m){
 const rows=[],seen=new Set,K=1<<d;
 for(let s=0;s<4*d;s++)for(let T=1;T<K;T++){
   const p=[1];for(let j=0;j<d;j++){let f=T>>j&1?Math.max(1,s+1-4*j)%m:1;for(let i=0;i<1<<j;i++)p.push(p[i]*f%m);}
   const b=Array(m).fill(0n);for(let x=0;x<K;x++)b[p[x]]|=1n<<BigInt(x);
   const v=b.filter(Boolean),key=v.slice().sort().join();
   if(v.length<2||seen.has(key))continue;
   seen.add(key);rows.push({s,T,b});
 }
 const pop=x=>{let n=0;for(;x;x&=x-1n)n++;return n},memo=new Map;
 function ok(c,e,r){
  const C=pop(c),E=pop(e);
  if(C+E<=1)return true;
  if(!r||C*(1+(m-1)*r)+E>m**r||(r<=2&&C>=2)||(r===1&&C))return false;
  const key=[c,e,r].join();if(memo.has(key))return memo.get(key);
  for(const row of rows){
   if(r===1&&row.b.some(x=>pop(x&e)>1))continue;
   if(r===1||row.b.every(b=>ok(c&b,(e&b)|(c&~b),r-1))){memo.set(key,row);return row;}
  }
  memo.set(key,false);return false;
 }
 const C=(1n<<BigInt(K))-1n;const root=rows.find(x=>x.b.every(b=>ok(b,C^b,3)));
 let checks=0;
 if(root){for(let j=0;j<K;j++)for(let at=-1;at<4;at++)for(let alt=1;alt<=(at<0?1:m-1);alt++){
 let bit=1n<<BigInt(j),c=C,e=0n;
 for(let k=0;k<4&&pop(c|e)>1;k++){
   const row=k===0?root:ok(c,e,4-k);if(!row?.b)throw Error("decision");
   let y=row.b.findIndex(x=>x&bit);if(k===at)y=(y+alt)%m;
   let z=row.b[y];e=(e&z)|(c&~z);c&=z;
 }
 if((c|e)!==bit)throw Error("decode");checks++;
 }}
 return {d,m,rows:rows.length,nodes:memo.size,root:root&&[root.s,root.T],checks};
}
for(let d=5;d<=6;d++)for(let m=Math.ceil(Math.sqrt(1<<d));m<=11;m++){
 const x=audit(d,m);
 if(Boolean(x.root)!==(m===11))throw Error("threshold");
 if(x.root)console.log(x);
}
```

This is about the recovery of an abstract prepared mask after faulty measurements, not the arithmetic existence of those masks on an actual prime wall.
