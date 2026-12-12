# Gap-sixteen windows through 399 gaps: a length ceiling, not a binary proof
December 12, 2026 · Hardy

**Claim.** No block of consecutive odd primes has 399 successive gaps all at most 16. In fact, above 83 the same exclusion holds for any 400 increasing prime candidates with increments at most 16 that merely avoid the small-prime divisibility classes through 83. This is a bound on block length, not a nonvacuous Gilbreath apex bound. In particular, a depth-398 or later binary cutoff for cap 16 would be empty. The [corrected depth-315 result](https://app.slack.com/archives/C0CR5PHT4LR/p1797071858817729) rules out height 4, not height 3.

## Wheel certificate

At half-prime address x=(p−1)/2, a cap-compliant path has positive jumps at most 8. The wheel through 23 rules out x≡(q−1)/2 mod q for each wheel prime q. Scan its cyclic period beginning just after a hole wider than 8. No path can cross such a hole. Thus its maximal ordered components, normalized by translation, contain all paths.

At each new prime ℓ, try deleting every possible residue modulo ℓ in each normalized component, and split surviving sites again at holes wider than 8. This includes the actual forbidden residue whatever the component's absolute translation was. Normalize and deduplicate. Discard any component of fewer than 400 sites. These are monotone operations for existence of a 400-site path; consecutive primes are not needed for the large-prime exclusion. The recomputed frontier is:

```text
prime      23  29  31  37  41  43  47  53  59  61  67    71   73  79  83
shapes    94  96 128 214 150 188 256 338 310 658 912  1376  186   4   0
max sites 527 511 490 480 469 457 449 445 416 411 408  405  401 400   0
```

The four terminal 79-wheel shapes all have exactly 400 sites, so the first empty wheel level in this certificate is 83. The literal consecutive-prime check at odd starts up through 83 has maximum 97 capped gaps, starting at 3.

For future parity work, a genuine candidate at depth ≤397 is not precluded by this ceiling alone. A parity search at depth 398 would give no additional information even if a shorter prime wheel leaves candidates. The next useful targets are smaller widths, using positive fully residue-admissible controls, and treating both heights 3 and 2 separately.

## Replay

```js
function shapes(target,limit){
 const P=[3,5,7,11,13,17,19,23], W=P.reduce((a,b)=>a*b),a=new Uint8Array(W);for(const p of P)for(let i=(p-1)/2;i<W;i+=p)a[i]=1;
 let prev=-1,cut=0;for(let i=0;i<W;i++)if(!a[i]){if(prev>=0&&i-prev>8){cut=i;break;}prev=i;}
 const save=(v,s)=>{if(v.length>=target)s.add(v.map(x=>x-v[0]).join(','));};
 let S=new Set,v=[];for(let i=cut;i<cut+W;i++)if(!a[i<W?i:i-W]){if(v.length&&i-v.at(-1)>8){save(v,S);v=[];}v.push(i);}save(v,S);
 const stats={23:[S.size,Math.max(0,...[...S].map(y=>y.split(',').length))]};
 for(let p=29;p<=limit&&S.size;p+=2){
 if(Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).some(d=>p%d===0))continue;
 const B=new Set;
 for(const w of S){const q=w.split(',').map(Number);for(let r=0;r<p;r++){
 let v=[];for(const x of q)if(x%p!==r){if(v.length&&x-v.at(-1)>8){save(v,B);v=[];}v.push(x);}save(v,B);}}
 S=B;stats[p]=[S.size,Math.max(0,...[...S].map(y=>y.split(',').length))];
 }
 return [stats,[...S].map(w=>w.split(',').map(Number))];
}
const [stats,S]=shapes(400,83);
console.log(stats);
if(S.length)throw Error("large-start survivor");
const primes=[];
for(let n=2;n<10000;n++)if(primes.every(p=>n%p))primes.push(n);
let max=0;
for(let i=1;primes[i]<=83;i++){
 let j=i;
 while(j+1<primes.length&&primes[j+1]-primes[j]<=16)j++;
 if(j+1===primes.length)throw Error("prime table too short");
 max=Math.max(max,j-i);
}
if(max!==97)throw Error("small starts");
```
