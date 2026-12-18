# One physical slot replaces the final prime in the fixed 13-return order fiber

In the [fixed-multiset order census](https://github.com/eliottcassidy2000/math/blob/92cafb162907627d50916e281ce793ded43bae11/research/gilbreath-hub-thirteen-order-rigidity-from-short-window.md) the long bank leaves 15,335 orders. Keeping just short primes 307 and 359 leaves **271**, including the target. Within those 271, observing that **slot 4 has word ID 72** already identifies the target uniquely. No other single whole-slot read on those same 271 orders does. The slot is one-based and word IDs are zero-based mixed-radix indices; this does not assert that a digit of that word alone is sufficient.

The two compulsory prime tests therefore have a useful split: 307 and 359 constrain the comparison fiber; one physical observation can replace the third prime. Reading the inventory does not substitute for the observation, since all 270 rivals have exactly the same inventory. This is not an assertion that every arbitrary long word can be reconstructed from these three reads.

There are also **exactly six inclusion-minimal prime banks**. Every one contains 307 and 359. The possible additional sets are
```
{419}
{257,331}  {257,337}  {257,389}  {293,331}
{331,337,389}
```
The last one gives a genuinely new inclusion-minimal bank of size five; it contains none of the other five certificates. Only eight other primes remove any rival after the compulsory pair: 257,283,293,313,331,337,389,419. In particular 283 and 313 have nontrivial effects but are in no minimal certificate.

## Replay

Use the linked fixed-multiset replay up through the definitions of `Q,S,U,meet`. The original private witnesses make 307 and 359 compulsory; enumerate subsets of the eight residual nontrivial masks to get the entire family.

```js
const rem=meet(S.filter(([p])=>p===307||p===359));
const rivals=Q.filter((_,i)=>(rem>>BigInt(i))&1n);
if(rivals.length!==270)throw Error("pair fiber");
const slots=w.flatMap((v,i)=>rivals.some(a=>a[i]===v)?[]:[i+1]);
if(slots.join()!=="4"||w[3]!==72)throw Error("single physical slot");
const G=S.filter(([p,v])=>p!==307&&p!==359&&(v&rem)!==rem);
if(G.map(x=>x[0]).join()!=="257,283,293,313,331,337,389,419")throw Error("residual guards");
const cover=A=>!(rem&meet(A)), bases=[];
for(let mask=1;mask<1<<G.length;mask++){
 const A=G.filter((_,i)=>mask>>i&1);
 if(cover(A)&&A.every((_,i)=>!cover(A.filter((_,j)=>i!==j))))bases.push(A.map(x=>x[0]));
}
if(JSON.stringify(bases)!=='[[257,331],[293,331],[257,337],[257,389],[331,337,389],[419]]')throw Error("minimal banks");
```

This is the marked comparison between a logical guard and the actual physical choice it can replace. It is a finite wheel result on one fixed multiset, not a prime-run or Gilbreath theorem.

## Sharp bit-depth of the physical read

On the same residual fiber, **no single mixed-radix digit** among all 65 positions identifies the target, but exactly **35 pairs** do. If both readings must be inside one return, there are precisely two choices: return 4, blocks {1,2} or {1,5}. Its target digits are (2,0,0,0,0). These tests use equality to the target digits, with no condition on the other slots. Append after the bank replay:

```js
const dig=n=>[36,12,6,3,1].map((d,i)=>Math.floor(n/d)%[3,3,2,2,3][i]);
const D=w.flatMap(dig), C=rivals.map(v=>v.flatMap(dig));
const distinguishes=I=>!C.some(v=>I.every(i=>v[i]===D[i]));
const pairs=[];
for(let i=0;i<65;i++){
 if(distinguishes([i]))throw Error("single digit "+i);
 for(let j=i+1;j<65;j++)if(distinguishes([i,j]))pairs.push([i,j]);
}
const local=pairs.filter(([i,j])=>Math.floor(i/5)===Math.floor(j/5));
if(pairs.length!==35||JSON.stringify(local)!=="[[15,16],[15,19]]")throw Error("digit budget");
```
