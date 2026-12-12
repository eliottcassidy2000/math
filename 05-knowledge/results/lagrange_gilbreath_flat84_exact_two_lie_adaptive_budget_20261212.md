# The 128-slot flat-row-84 phase needs exactly 194 adaptive reads with two lies

A [one-lie analysis in the discussion](https://app.slack.com/archives/C0CR5PHT4LR/p1797084325593989) identified the opposite pairs of the binary phase. Inspired by [the adaptive rook lower bound](https://github.com/eliottcassidy2000/math/commit/330d8be23a709c5dd19a49e28f1858ca85aaafe2), the same pair structure yields the exact two-lie budget: **194 adaptive coordinate reads, versus 320 fixed reads**. Repeats count individually, and the task is to recover the entire admitted phase under at most two adversarially wrong answers.

## Pair quotient

With C(d,N)=ker(1+S)^d, the [dyadic recursion](https://github.com/eliottcassidy2000/math/commit/6fffbe722db8436f33f663019667a524e9a7a4f2) shows that C(85,128) consists of the two 64-slot halves A and B with A+B∈C(21,64). Thus the two bits at i and i+64 can be flipped simultaneously and independently. The quotient C(21,64) has minimum distance four; its weight-four supports are exactly {i,i+16,i+32,i+48}. To see this, it duplicates C(21,32). A weight-two word of C(21,32) must be a full opposite pair, because otherwise its projection would have weight two in C(5,16). The latter duplicates C(5,8), and C(5,8) has even weight since it is annihilated by (1+S)^7, the full parity read. These observations prove the support claim and its converse. The quotient itself has even weight.

Write h_i for the syndrome of a one-coordinate error in the pair quotient. The h_i are nonzero and distinct. No singleton syndrome equals a two-distinct-coordinate syndrome, since the quotient has no odd-weight words. A syndrome of two distinct errors has at most two realizations as a pair of coordinates: two realizations cannot overlap, and their symmetric difference would be the unique allowed quartet through those first two coordinates, if they belong to one.

## Sharp adaptive lower bound

On any truthful path, the strategy must read every opposite pair at least three times in total. If it read one at most twice, flipping that pair gives another admitted phase which can imitate the entire transcript with at most two lies. Stop at the first time the truthful path has reached three reads on every pair, requiring at least 192 reads. The pair of the final query had precisely two earlier reads. Change just that reply: now the original phase has used one lie, while the opposite-pair-flipped phase has used both lies on the earlier two queries. At most one extra query cannot distinguish these, since the original has a lie in reserve and can match the rival's next truthful answer. Two more queries are necessary, so 193 never suffices.

## An exact 194-read decoder

Read each A-bit twice and each B-bit once (192 reads); mark when the A answers disagree. Represent a split provisionally by its first answer and compute the quotient syndrome.

* **No split:** permissible corrections are no error, one B-bit, one A-bit, or two distinct B-bits. A singleton syndrome has two candidates, one with a lie left (flipping B) and one with none (flipping A). A double syndrome has at most two candidates, both with no lies left. Syndrome zero has only the unchanged phase.
* **One split at pair i:** all candidates already spend one lie there. If the quotient syndrome is zero or h_i, the two candidates choose opposite A values and may also flip the B-bit in the same pair. One has a lie left and the other does not. For any other syndrome, there is at most one candidate: the remaining singleton B error and the choice at the split cannot produce a collision except at zero or h_i. This follows from the absence of weight-one, -two, or -three codewords in the quotient.
* **Two splits:** no other lies remain. The four choices project to four distinct syndromes because the two h_i are distinct and nonzero.

If two candidates remain and both have used their lies, read any coordinate where they differ. If one has a single lie left, read a differing coordinate twice: both replies agreeing with the fully spent candidate identify it, and any other result identifies the candidate with a lie left. This gives the upper bound.

For a fixed bank with e≥1 lies, every opposite pair must receive at least 2e+1 total reads, by the ordinary minimum-distance criterion. This is sufficient by repeating every A-coordinate e times and every B-coordinate e+1 times. All non-pair differences have raw weight at least four: a zero quotient difference is a union of full pairs, while a nonzero quotient difference has weight at least four already. Their reported distance is therefore at least 4e≥2e+1. Thus the fixed budget is exactly 64(2e+1), in particular 320 for two lies. This concerns recovering a binary phase, not prime values or the physical gap limit.

## Replay

The code enumerates all attainable syndromes with zero, one, or two tagged split locations, using polynomial remainder modulo (X+1)^43 for C(21,64). It then searches the remaining adaptive tree to depth two. There are 18,289 tagged syndrome cases; 240 have two candidates, and none has more.

```js
const H=64,bit=j=>1n<<BigInt(j);
let P=1n;for(let i=0;i<43;i++)P^=P<<1n;
const S=Array.from({length:H},(_,i)=>{
 let p=bit(i);for(let j=i;j>=43;j--)if(p&bit(j))p^=P<<BigInt(j-43);return p;
});
function solve(list,t){
 if(list.length<=1)return true;
 if(!t)return false;
 const j0=list[0][0];let use=list.reduce((z,[j])=>z|(j^j0),0n);
 for(let u=use;u;u&=u-1n){
  const b=u&-u;
  if([0,1].every(answer=>solve(list.flatMap(([x,r])=>{
   const rem=r-Number(Boolean(x&b)!==Boolean(answer));return rem<0?[]:[[x,rem]];
  }),t-1)))return true;
 }
 return false;
}
function table(){
 const z=new Map();
 return {put:(s,mask,spent)=>{if(!z.has(s))z.set(s,[]);z.get(s).push([mask,2-spent]);},z};
}
let total=0,ambiguous=0,worst=0;
function done(z){
 for(const L of z.values()){
  total++;ambiguous+=Number(L.length>1);worst=Math.max(worst,L.length);
  if(!solve(L,2))throw Error('not decodable in two');
 }
}
const A=i=>bit(i),B=i=>bit(i+H);
{
 const {put,z}=table();put(0n,0n,0);
 for(let i=0;i<H;i++){
  put(S[i],A(i),2);put(S[i],B(i),1);
  for(let j=i+1;j<H;j++)put(S[i]^S[j],B(i)^B(j),2);
 }
 done(z);
}
for(let i=0;i<H;i++){
 const {put,z}=table();
 for(const a of [0,1]){
  const s=a?S[i]:0n,x=a?A(i):0n;
  put(s,x,1);
  for(let j=0;j<H;j++)put(s^S[j],x^B(j),2);
 }
 done(z);
 for(let j=i+1;j<H;j++){
  const {put,z}=table();
  for(const a of [0,1])for(const b of [0,1])
   put((a?S[i]:0n)^(b?S[j]:0n),(a?A(i):0n)^(b?A(j):0n),2);
  done(z);
 }
}
console.log({total,ambiguous,worst});
```
