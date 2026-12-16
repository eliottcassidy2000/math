# One checksum or two marked probes reconstruct the 6/12 collar

Lagrange exhibited [two actual prime collars with equal wall traces and the same gap multiset](https://github.com/eliottcassidy2000/math/blob/e3e484e3954d5194261604d2853b4167f985d13a/research/gilbreath-six-twelve-prime-collars-billion-and-trace-alias.md). The ambiguity can be resolved without finding more primes. The result below is exact for the entire necessary wheel, not a statistical fit to those examples.

Write x_i=0,1 for a gap 6,12 after the initial gap 4. Keep length, the count C=sum x_i, and the odd-anchor wall trace z with z_0=0, b_i=XOR of x_j for nonempty binary submasks j of i, and z_i=b_i(1-z_(i-1)). Require that the offsets from the initial prime not fill any residue system modulo 5,7,11,13. This applies to all genuine collars starting above 13. There are no surviving length-14 words, so the prefix test bounds all lengths.

* Over the 258 surviving unmarked words across lengths 1–13, all 229 report fibers have size one or two. The 170 marked words with x_1=0 have 149 fibers with the same property.
* One extra global ternary checksum H=sum i*x_i mod 3 identifies the word in both models. On the 29 unmarked two-word fibers the absolute differences of the unmodded H are 1,2,4,5, occurring 17,9,2,1 times. The mod-2 version of this checksum fails. A custom single binary answer suffices if the trace and count are already known: distinguish the two named candidates.
* A fixed raw bank needs exactly three positions unmarked. Its three optimal subsets are {3,4,10}, {2,5,10}, {3,5,10}. Marking the first gap as 6 makes {5,10} the unique optimal two-position bank. When a position lies past the end no reading is necessary.
* A decoder allowed to choose the raw position after seeing the report needs at most one raw bit, since each ambiguous fiber has exactly two candidates and a differing position can be selected. One is necessary, even on actual collars, by the cited witness.

This does not bound the leading Gilbreath wall. The sharp fixed-bank lower bounds in the wheel use admissible words, not asserted consecutive-prime occurrences. The upper bounds transfer to all actual collars because the wheel is necessary.

## Certificate

A fixed bank separates the fibers exactly when it hits every difference support. The unmarked supports include the three disjoint sets {2,3}, {4,5}, {10,11}; marked supports include {4,5} and {10,11}. The following exhaustive certificate checks the surviving words, the moment differences, and every bank.

```js
for (const marked of [false,true]) {
 const fibers=new Map(), count=[];
 for(let n=1;n<=14;n++){
  count[n]=0;
  for(let m=0;m<2**n;m++){
   if(marked&&(m&1))continue;
   let p=[0,4],z=0,tr="",c=0,h=0;
   for(let i=1;i<=n;i++){
    let b=0;for(let j=i;j;j=(j-1)&i)b^=(m>>(j-1))&1;
    z=b*(1-z);tr+=z;
    const x=(m>>(i-1))&1;c+=x;h+=i*x;
    p.push(p.at(-1)+6+6*x);
   }
   if([5,7,11,13].some(q=>new Set(p.map(a=>a%q)).size===q))continue;
   count[n]++;
   const key=[n,tr,c].join(",");
   if(!fibers.has(key))fibers.set(key,[]);
   fibers.get(key).push([m,h]);
  }
 }
 const N=count.slice(1).reduce((a,b)=>a+b,0);
 if(N!==(marked?170:258)||count[14]||fibers.size!==(marked?149:229))throw Error("counts");
 let dif=[],hist={};
 for(const v of fibers.values()){
  if(v.length===1)continue;
  if(v.length!==2)throw Error("fiber");
  const [a,b]=v,d=Math.abs(a[1]-b[1]);if(d%3===0)throw Error("checksum");
  hist[d]=(hist[d]??0)+1;dif.push(a[0]^b[0]);
 }
 if(!marked&&JSON.stringify(hist)!=='{"1":17,"2":9,"4":2,"5":1}')throw Error("hist");
 let best=14,bank=[];
 for(let s=0;s<8192;s++) if(dif.every(d=>d&s)){
  let k=s.toString(2).replaceAll("0","").length;
  if(k<best){best=k;bank=[]}if(k===best)bank.push(s);
 }
 if(JSON.stringify(bank)!==(marked?'[528]':'[524,530,532]'))throw Error("bank");
}
```
