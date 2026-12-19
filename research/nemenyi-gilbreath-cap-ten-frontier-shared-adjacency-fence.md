# A one-prime selector for the cap-ten frontier

The [46-gap frontier census](https://github.com/eliottcassidy2000/math/blob/9e29d8072660511c16786f7b3f3d72d8f59e4ff2/research/nemenyi-gilbreath-cap-ten-frontier-four-admissible-words.md) has two admissible height-2 words up to reflection, differing by the single offset 78 versus 82. Their difference triangles become identical in row 3. Borrowing the [composite-blocker fence](https://github.com/eliottcassidy2000/math/blob/a77ee6c09138be9b9bd605b53aa5a6c8ddb188d4/research/gilbreath-pentagon-extremizer-sharp-composite-blocker-wheel.md) gives an exact arithmetic distinction:

- The least possible largest blocker prime is **53** with 78 present; it is **59** with 82 present.
- Both fences can use the same assignments except at prime **53**, which selects the missing offset by its residue. The shared maximum 59 is optimal, by the individual lower bound for the 82 branch.
- With the unique choices through 23 installed, seven further odd blockers are necessary at the respective minimum cutoffs. There are 10 minimum completions for 78 at cutoff 53, and 32 for 82 at cutoff 59.

A blocker (p,r) prescribes start n≡−r mod p; a permitted r misses the named offsets, and covers every hole in that class. Start odd, so only even offsets need odd blockers. The forced choices through prime 23 are (3,2),(5,4),(7,6),(11,4),(13,11),(17,5),(19,13),(23,11), common to both words. They leave six common holes 58,142,150,162,190,288 and one other hole, either 78 or 82. For the cutoff test there is no loss in installing all forced choices: each is the only one allowed at its prime and cannot remove any coverage.

One shared completion for the six common holes is (29,27),(37,2),(41,26),(43,33),(47,11),(59,24). Prime 53 covers the remaining hole: take r=29 with 78 present and r=25 with 82 present. No shared choice hits either selector site. CRT gives the following starts, in both cases modulo 62024527424329439970:

| present offset | start residue |
|---:|---:|
|78|56735370673027982041|
|82|1732487862773573011|

Each progression forces all intervening unmarked integers composite for starts larger than all blocker primes. Each progression leaves an admissible family of 47 linear forms at the named offsets: for primes used by the progression, every form is a unit; at an unused prime, translation and multiplication by the progression modulus permute residue classes, and the offset set already omits a class. Hence Dickson for either explicit family would produce an actual extremizer to the [47-gap binary cutoff](https://github.com/eliottcassidy2000/math/blob/acb7d634bddd496bb7bb3165fc59187c35580106/research/gilbreath-cap-ten-sharp-binary-cutoff-47.md). The fixed composites are proved; simultaneous primality is not.

## Exact cutoff certificate

Leave the seven unforced holes as a mask. Process each prime once, adjoining the mask for one permitted residue or leaving the previous mask unmodified. Each bank stores the least number of extra residues and the count of that cost. This is a finite search on named holes, not a density estimate.

```js
const base=[0,10,12,16,18,28,30,36,40,42,46,52,60,66,72,78,88,96,100,106,112,120,130,138,148,156,166,168,178,186,196,198,208,210,220,228,238,240,250,252,256,262,270,276,280,282,292];
const F=[[3,2],[5,4],[7,6],[11,4],[13,11],[17,5],[19,13],[23,11]];
const S=[[29,27],[37,2],[41,26],[43,33],[47,11],[59,24]];
const ps=[29,31,37,41,43,47,53,59];
const pairs=[];
for(const a of [78,82]){
 const x=base.map(v=>v===78?a:v);
 const miss=p=>Array.from({length:p},(_,i)=>i).filter(i=>!x.some(v=>v%p===i));
 if(F.some(([p,r])=>miss(p).join()!==String(r)))throw Error("prefix");
 const H=Array.from({length:147},(_,i)=>2*i).filter(v=>!x.includes(v));
 const R=H.filter(v=>F.every(([p,r])=>v%p!==r));
 let bank=new Map([[0,[0,1]]]), answer;
 for(const p of ps){
  const next=new Map(bank);
  for(const r of miss(p)){
   const t=R.reduce((s,v,i)=>s|((v%p===r)<<i),0);
   for(const [u,[k,c]] of bank){
    const m=u|t;if(u===m)continue;
    const z=next.get(m);
    if(!z||z[0]>k+1)next.set(m,[k+1,c]);
    else if(z[0]===k+1)next.set(m,[k+1,z[1]+c]);
   }
  }
  bank=next;
  if(bank.has(127)){answer=[p,...bank.get(127)];break;}
 }
 pairs.push(answer);
 const z=a===78?82:78, guard=[...F,...S,[53,z%53]];
 const n=a===78?56735370673027982041n:1732487862773573011n;
 const W=guard.reduce((m,[p])=>m*BigInt(p),2n);
 if(W!==62024527424329439970n || n%2n!==1n ||
    guard.some(([p,r])=>!miss(p).includes(r)||(n+BigInt(r))%BigInt(p)) ||
    H.some(v=>guard.every(([p,r])=>v%p!==r)))throw Error("CRT");
}
if(JSON.stringify(pairs)!=="[[53,7,10],[59,7,32]]")throw Error(pairs);
```
