# At six bits, the feedback modulus stays 11 without repeating addresses

The [six-bit feedback minimum](https://github.com/eliottcassidy2000/math/blob/bd59dc9ddc7e89a3c6940176f22ec6fca2fb93f4/research/hardy-gilbreath-six-mask-feedback-lowers-modulus-to-eleven.md) of 11 survives the additional constraint that no address is reused on any branch, even with another guard. The worst-case budget is four reports with one arbitrary erroneous residue. The same protocol can finish *every clean transcript within three reports*. That clean latency is optimal within the four-report budget. For comparison the tree search gives the same clean and worst-case latencies at widths four and five with the same modulus and distinct-address rule.

The lower modulus bound holds already with address reuse allowed, so only the modulus-11 upper certificates need a new search. A first address/guard for six bits is (17,31). Keep the used address set in the state, and retain the zero-lie and spent-lie candidate masks. If only one query remains and there is still a clean candidate, require the mask to be identified already. This is exactly the clean latency condition because all clean branches are feasible and unresolved clean branches would use a fourth read.

If every clean path were to stop by two, every possible correct mask would have to be individually isolated by the *first* report: another mask in its first-answer fiber can mimic the second answer with at most one lie. Thus the first report would have to be globally injective, which is impossible at modulus 11 even at width four. Three clean reads are therefore necessary. And three worst-case reads are impossible for the same first-report obstruction at this modulus.

## Exact replay
```js
function audit(d,m){
 const rows=[],seen=new Set,K=1<<d;
 for(let s=0;s<4*d;s++)for(let T=1;T<K;T++){
   const p=[1];for(let j=0;j<d;j++){let f=T>>j&1?Math.max(1,s+1-4*j)%m:1;for(let i=0;i<1<<j;i++)p.push(p[i]*f%m);}
   const b=Array(m).fill(0n);for(let x=0;x<K;x++)b[p[x]]|=1n<<BigInt(x);
   const v=b.filter(Boolean),key=s+':'+v.slice().sort().join();
   if(v.length<2||seen.has(key))continue;
   seen.add(key);rows.push({s,T,b});
 }
 const pop=x=>{let n=0;for(;x;x&=x-1n)n++;return n},memo=new Map;
 function ok(c,e,r,used){
  const C=pop(c),E=pop(e);
  if(C+E<=1)return true;
  if(r===1&&C)return false;
  if(!r||C*(1+(m-1)*r)+E>m**r||(r<=2&&C>=2)||(r===1&&C))return false;
  const key=[c,e,r,used].join();if(memo.has(key))return memo.get(key);
  for(const row of rows){if(used>>row.s&1)continue;
   if(r===1&&row.b.some(x=>pop(x&e)>1))continue;
   if(r===1||row.b.every(b=>ok(c&b,(e&b)|(c&~b),r-1,used|(1<<row.s)))){memo.set(key,row);return row;}
  }
  memo.set(key,false);return false;
 }
 const C=(1n<<BigInt(K))-1n;const root=rows.find(x=>x.b.every(b=>ok(b,C^b,3,1<<x.s)));
 let checks=0;
 if(root){for(let j=0;j<K;j++)for(let at=-1;at<4;at++)for(let alt=1;alt<=(at<0?1:m-1);alt++){
 let bit=1n<<BigInt(j),c=C,e=0n,used=0;
 for(let k=0;k<4&&pop(c|e)>1;k++){
   const row=k===0?root:ok(c,e,4-k,used);if(!row?.b)throw Error("decision");
   if(used>>row.s&1)throw Error('repeated address');used|=1<<row.s;let y=row.b.findIndex(x=>x&bit);if(k===at)y=(y+alt)%m;
   let z=row.b[y];e=(e&z)|(c&~z);c&=z;
 }
 if((c|e)!==bit)throw Error("decode");checks++;
 }}
 return {d,m,rows:rows.length,nodes:memo.size,root:root&&[root.s,root.T],checks};
}
for(let d=4;d<=6;d++){
 const r=audit(d,11);
 if(!r.root||r.checks!==(1<<d)*41)throw Error("missing certificate");
 console.log(r);
}
```

This extends [the four-bit distinct-address audit](https://github.com/eliottcassidy2000/math/blob/604c10c9816b3b2c1801359e9f716ebe66e50694/research/gilbreath-four-mask-adaptive-distinct-address-four-reads.md). All genuine and arbitrary wrong symbols, including symbols in empty fibers, are admitted. No claim is made about prime pattern realization from a prepared mask.
