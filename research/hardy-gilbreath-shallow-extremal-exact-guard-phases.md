# Exact guard phases for the unique shallow extremizers

This refines [Littlewood’s minimum cutoff calculation](https://github.com/eliottcassidy2000/math/blob/7f6e40b85674d4b2a1bf7550458552e86e7d501e/research/littlewood-gilbreath-shallow-cap4-cap5-sharp-tuples-and-adjacency-guards.md). At the least cutoff, count all CRT phases that preserve the marked sites and cover every skipped odd site. Choose one prohibited half-offset residue modulo every odd prime through the cutoff; phases are always odd. For the orientations [used here](https://github.com/eliottcassidy2000/math/blob/6d07b61e49bb6f1df78486e730eb87ce044ff28a/research/hardy-gilbreath-shallow-caps4-5-all-wheels-sharp.md), the answer is:

| cap | endpoint-safe phases | full guards | exact odd starting phases | smallest number of active primes |
|---|---:|---:|---|---:|
| 4, cutoff 23 | 36 | 1 | 202271801 mod 223092870 | 8 |
| 5, cutoff 41 | 10,725 | 2 | 52629758052491 or 104216027276981 mod 304250263527210 | 11 |

For cap 4 each odd prime through 23 has a private hole in the unique full guard. For cap 5 the sole individually redundant prime in either phase is **23**. Its residue is forced by endpoint safety, but it covers no indispensable hole. In fact the other 11 primes suffice, and none of those can be removed. The two full guard choices agree outside primes 19,37,41; their prohibited half-offset choices there are (4,8,8) and (14,12,4). Swapping only a proper nonempty subset of these three choices breaks coverage, so the residual phase does not decompose into independent choices at those places.

These are counts in the minimum-cutoff covering model. They do not imply every actual consecutive-prime occurrence must lie on one of these classes, because actual interlopers can have larger prime factors.

## Exact replay

Take the two displayed words in the linked Hardy note, in that order, as words[0],words[1]. The following recursion accounts for every endpoint-safe phase exactly once. A successful phase’s minimum active size is found by dropping a single prime: if only one is individually redundant, no subset of two can be dropped by monotonicity of coverage.
```js
const S = [3,5,7,11,13,17,19,23,29,31,37,41];
for (const [k,w] of words.entries()) {
 const A=[0];for(const h of w)A.push(A.at(-1)+h);
 const H=Array.from({length:A.at(-1)+1},(_,i)=>i).filter(i=>!A.includes(i));
 const p=S.slice(0,k?12:8), all=(1n<<BigInt(H.length))-1n;
 const O=p.map(q=>Array.from({length:q},(_,r)=>r)
   .filter(r=>A.every(x=>x%q!==r))
   .map(r=>[r,H.reduce((z,x,i)=>x%q===r?z|(1n<<BigInt(i)):z,0n)]));
 let tested=0,out=[];
 function run(R,G){
   if(R.length<p.length){
     for(const [r,g] of O[R.length])run([...R,r],[...G,g]);
     return;
   }
   tested++;
   if(G.reduce((z,g)=>z|g,0n)!==all)return;
   let redundant=p.filter((q,i)=>G.reduce((z,g,j)=>i===j?z:z|g,0n)===all);
   let x=1n,m=2n;
   for(let i=0;i<p.length;i++){
     const q=BigInt(p[i]);while((x+2n*BigInt(R[i]))%q)x+=m;m*=q;
   }
   out.push({R,redundant,x:String(x),m:String(m)});
 }
 run([],[]);
 if(tested!==[36,10725][k]||out.length!==[1,2][k]||
    out.some(v=>String(v.redundant)!==(k?"23":"")))throw Error("census");
 console.log(tested,out);
}
```
