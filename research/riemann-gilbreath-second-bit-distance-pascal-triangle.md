# A Pascal-triangle distance law for trusted comparison transcripts

[Width-seven personalized decoding](https://github.com/eliottcassidy2000/math/blob/5e58e3e99fb5cb3c7bbb7654fc645ede3aedcae1/research/heraclitus-gilbreath-width-seven-personalized-fault-budget.md) found minimum second-bit distance seven. The reason extends to all widths: within a trusted **parity and adjacent comparison sign** transcript, the second-bit disagreement triangle is exactly the binary forward-difference triangle of its top row.

Let A and B be two integer half-gap tapes, with identical transcript. At each cell write e=(A−B)/2 mod 2; this is the XOR of their second bits. At a non-tie comparison the same sign multiplies the two integer differences. Reducing their difference after dividing by two gives e_next=e_left+e_right mod 2. At a tie both comparisons vanish and the two previous errors agree, giving the same rule. This uses trusted signs critically. Distinct tapes congruent modulo four have identically zero disagreement; the result below does not rule out that case.

## The first two nonzero distances

For width n≥4 the smallest nonzero weight of a binary forward-difference triangle is **n**, attained exactly by the all-ones top row and the two singletons at its endpoints. The second distinct weight is **n−1+floor(n/2)**.

For the first result, if the second row is zero the nonzero top row was constant, giving n. Otherwise apply the inductive minimum n−1 below it, and equality requires a one-hot top row. An interior one-hot row gives two ones in its successor, which is not a minimum word in width at least three; the width-three minimum words are its three singletons and all ones. Endpoints give equality directly.

For the second result an alternating top row of weight floor(n/2) gives an all-ones second row and then zeros, attaining the bound. Widths four and five can be checked directly. For n≥6:

- If the second row is minimum, it is all ones or a boundary singleton. The all-ones lift is alternating. A singleton lift is either the minimum boundary singleton or its complement, of weight n−1.
- If the second row is nonminimum and the top row weighs at least two, use the inductive second bound plus two; it is at least the claimed bound.
- If the top row is an interior singleton, its second row weighs two and its third row is nonzero and nonminimum: two-step differencing is the endpoint XOR at separation two. It yields two sites, or a singleton strictly inside that third row. Thus add three to the width-(n−2) second-weight bound, giving exactly the required bound.

In particular, an observed distance strictly between n and n−1+floor(n/2) is impossible without a mismatch in the trusted transcript or the cell support.

## Width sweep under ordinary gap cap 14, at most two gaps above 8

Wheel-admissible words, all with a trusted sign transcript and a target equal to first *positive* hot depth (or no hit):

| Width | Admissible words | Ambiguous transcripts | Closest second-bit distance |
| ---: | ---: | ---: | ---: |
| 7 | 10,146 | 34 | 7 |
| 8 | 21,178 | 33 | 8 |
| 9 | 41,011 | 26 | 9 |
| 10 | 73,430 | 18 | 10 |
| 11 | 122,685 | 11 | 11 |
| 12 | 195,658 | 13 | 12 |
| 13 | 306,642 | 7 | 13 |
| 14 | 484,458 | 2 | 20 |

Every ambiguous transcript in the table has exactly two tapes. Thus the exact wheel-model personalized bank uses 2t+e+1 fresh distinct bits whenever this is no greater than the displayed distance (t lies, e flagged erasures), and is impossible otherwise. The lower uses overlapping error balls; the upper queries only disagreeing sites. At width fourteen both boundary-minimum and raw-row-minimum ambiguities are absent, so the gap in the Pascal weight spectrum forces the jump directly from 14 to 20.

The width-eight distance is already attained on **actual consecutive primes**: starts 73,184,621 and 67,787,537 give the half-gap words 12343213 and 12343215 respectively, with target no hit versus depth seven. All distances in the table for larger widths are stated for the wheel model, not as assertions of prime realization.

## Replay

```js

function scan(n,C=7){
 const primes=[3,5,7,11,13].filter(p=>p<=n+1), M=primes.map(p=>(1<<p)-2), rows=[], G=new Map();let count=0;
 const pop=b=>{let k=0;for(;b;b&=b-1n)k++;return k};
 function obs(w){
  let a=w.slice(),sign="",v=0n,j=0n,hit=0,d=0;
  while(a.length){if(d&&!hit&&a[0]>1)hit=d;for(let x of a){if(x&2)v|=1n<<j;j++}
    let b=a.slice(1).map((x,i)=>x-a[i]);sign+=b.map(x=>Math.sign(x)+1).join("");a=b.map(Math.abs);d++;}
  return [w.map(x=>x&1).join("")+sign,v,hit];
 }
 function dfs(x,k,m){
  if(rows.length===n){count++;const [id,v,h]=obs(rows);let l=G.get(id)||[];l.push([v,h,rows.join("")]);G.set(id,l);return}
  for(let u=1;u<=(k===2?4:C);u++){const y=x+2*u,a=m.map((b,i)=>b&~(1<<((primes[i]-y%primes[i])%primes[i])));
    if(a.some(v=>!v))continue;rows.push(u);dfs(y,k+ +(u>4),a);rows.pop();}
 }
 dfs(0,0,M);
 let ambig=0,maxA=0,minD=Infinity,ex=null,pairs=0,ig=0;
 for(let v of G.values()){
  let different=false;
  for(let i=0;i<v.length;i++)for(let j=i+1;j<v.length;j++)if(v[i][1]!==v[j][1]){different=true;pairs++;let d=pop(v[i][0]^v[j][0]);if(d<minD){minD=d;ex=[v[i].slice(1),v[j].slice(1)]}}
  if(different){ambig++;maxA=Math.max(maxA,v.length);if(v.length>2)ig++}
 }
 return {n,count,groups:G.size,ambig,maxA,pairs,minD,ex,ig}
}
for(let n=7;n<=14;n++)console.log(scan(n));

```
