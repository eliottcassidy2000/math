# Complete gap wheels for the new shifted row-85 depth-164 and depth-167 words

The new [shifted row-85 witnesses](https://github.com/eliottcassidy2000/math/commit/4c16a56d7face2f1bc3147752e723b7474cc3630) have small complete gap wheels: the depth-167 witness uses primes through **281**, and the depth-164 witness uses primes through **281**. The same cutoffs work for their reversals. These are the new named witnesses from beyond the old depth-163 frozen family; [Riemann's cutoff 281 for the eighteen frozen words](https://github.com/eliottcassidy2000/math/commit/94b9f00642c307b23bb2022c8489fabad7f2f238) does not cover either one.

Each listed wheel is a single CRT progression in which all intermediate positions are forced composite for sufficiently large starts. Every marked position remains locally admissible, so Dickson's conjecture would give infinitely many consecutive-prime realizations in each progression. No actual occurrence is proved. In the other direction, [Cauchy's bounded exact sieve](https://github.com/eliottcassidy2000/math/commit/fc1a611df0a5a0937513ab4b32101c2256e55d8e) excludes the specified depth-167 forward/reverse words through 10^44, and the depth-164 pair through 10^41. The statements are compatible. The cutoffs in this note are upper bounds, not optimality claims.

## Certificate and verification

For half-offset a, the physical position is y+2a. A pair (p,r) means y ≡ −2r mod p, so that all half-offsets congruent to r are excluded. Odd physical offsets are excluded by using an odd start. In the two literal lists below, no marked offset belongs to a chosen residue, and every gap offset belongs to at least one. To find the lists, maintain the number of covers per gap. Pick an uncovered gap, then prefer a legal residue with high weight of newly covered gaps minus the weight of currently private gaps that would lose their cover. Increase weights on persistent misses and temporarily suppress moving the same prime again. The search is heuristic; every positive certificate is replayed independently with exact integer arithmetic.

For the reversed word the half-offset map is a ↦ W−a, where W is its half-span. Thus each residue r is replaced by W−r mod p, preserving legality and coverage. The replay checks the cap, the literal unsigned apex, the shifted row-85 slice, the original tuple admissibility, and every forward and reverse physical site after assembling CRT. For primes dividing the modulus the listed marked affine forms are never zero modulo that prime; for all other primes the affine step is invertible and the original tuple omission test applies. Primes larger than the number of sites cannot be saturated.

```js
const rows=[["169518795633343932975435127578157275337896757992121578159433923396739356723739923613965136573695169596375457543576959615769576953615361596973653769956979657327998999198",281,[[3,2],[5,4],[7,6],[11,6],[13,10],[17,8],[19,15],[23,9],[29,13],[31,9],[37,25],[41,17],[43,28],[47,3],[53,19],[59,58],[67,58],[71,3],[83,58],[61,23],[73,38],[79,34],[89,40],[97,95],[101,42],[103,2],[107,61],[109,31],[113,81],[127,18],[131,45],[137,93],[139,78],[149,15],[151,89],[157,139],[163,12],[167,67],[173,15],[179,3],[181,47],[191,97],[193,113],[197,119],[199,196],[211,62],[223,52],[227,162],[229,43],[233,89],[239,126],[241,106],[251,99],[257,201],[263,33],[269,211],[271,80],[277,74],[281,65]]],["199989972375679965996735637369516951635967594951695961536975457365996159637563156931632993732765315367398933495187512129975949873357275187572153457923934333659781594",281,[[3,2],[5,2],[7,6],[11,4],[13,7],[17,9],[19,12],[23,18],[29,18],[31,24],[37,25],[41,23],[43,13],[47,30],[53,52],[61,52],[59,17],[67,39],[71,18],[73,23],[79,77],[83,62],[89,60],[97,46],[101,60],[103,18],[107,21],[109,32],[113,22],[127,58],[131,70],[137,37],[139,65],[149,38],[151,79],[157,51],[163,95],[167,88],[173,13],[179,17],[181,130],[191,94],[193,3],[197,194],[199,53],[211,102],[223,108],[227,49],[229,40],[233,190],[239,166],[241,240],[251,93],[257,16],[263,35],[269,123],[271,75],[277,14],[281,122]]]];

const prime=[];for(let p=2;p<=281;p++)if(prime.every(q=>p%q))prime.push(p);
function check([word,cap,pairs],reverse=false){
 if(reverse)word=[...word].reverse().join("");
 const marks=[0];for(const v of word)marks.push(marks.at(-1)+Number(v));
 const W=marks.at(-1), A=new Set(marks);
 let row=[...word].map(Number);for(let j=0;j<word.length;j++){
  if(j===85&&(!row.includes(7)||row.some(x=>x!==1&&x!==7)))throw Error('row 85');
  if(row.length===1)break;
  row=row.slice(1).map((v,i)=>Math.abs(v-row[i]));
 }if(row[0]!==6)throw Error('apex');
 for(const p of prime.filter(p=>p>2&&p<=marks.length))
  if(new Set(marks.map(x=>x%p)).size===p)throw Error('inadmissible');
 const seen=new Set();let y=1n,R=2n;
 for(let [p,r] of pairs){
  if(p<3||p>cap||!prime.includes(p)||r<0||r>=p||seen.has(p))throw Error('illegal choice');
  seen.add(p);if(reverse)r=((W-r)%p+p)%p;
  let t=BigInt((p-2*r%p)%p),q=BigInt(p);
  while(y%q!==t)y+=R;R*=q;
 }
 if(!seen.has(cap))throw Error('cutoff not used');
 for(let x=0;x<=2*W;x++){
  const t=y+BigInt(x), hit=t%2n===0n||pairs.some(([p])=>t%BigInt(p)===0n);
  if(hit===(x%2===0&&A.has(x/2)))throw Error('coverage '+x);
 }
 return {depth:word.length-1,reverse,W,cap,marks:A.size,R:R.toString(),y:y.toString()};
}
for(const a of rows){console.log(check(a));console.log(check(a,true));}

```
