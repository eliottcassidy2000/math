# The five-site apex selector has an exact wheel test

Follow [the sharp adaptive collar for the five-site tile](https://github.com/eliottcassidy2000/math/blob/272d0dd2b5fd1be4b8b5351688f78d24ef8b27e4/research/hadamard-gilbreath-five-site-collar-no-fixed-length.md). For a tape of n=5r+c sites, the label is zero except for the chosen set E⊆{2,7,…,5r−3} of middle sites carrying a 1. At integer drift s≥2, the desired primes are P+2(si+1[i∈E]). Write h=P/2 mod p at each odd p, and suppose all selected prime values exceed p. All below are tests for the wheel/these affine tapes.

* If p divides s, phase h only has to avoid the at most two negative label values.
* If p=5 and 5 does not divide s, there is exactly one permitted phase, h≡−2s, **if and only if every middle bit is 1**. At zero middle bits there would be a multiple of 5. The other four residue classes for the phase already hit a compulsory zero-label site in the first block.
* For p≠5 active and 2p≤n, there is **no** admissible phase. Every residue occurs at two sites a distance p apart, and those two sites cannot both be middle sites, so compulsory zeros fill the wheel.
* For p≠5 active and p≤n<2p, the exact phases are
  ```
  h = −s i mod p where i∈E ∩ [n−p,p−1],
  and no j∈E has j≡i−s⁻¹ mod p.
  ```
  The interval lists precisely the indices occurring once modulo p. Every double residue has a compulsory zero, so a hole can only come from a singleton raised middle. A raised site j refills that hole exactly under the displayed congruence.
* For p>n every individual word is admissible (there are fewer than p selected offsets). A common phase for a fibre uses the union instead, and need not pass automatically at these primes.

Consequences: for any actual consecutive-prime tape in this family above the small primes, its drift is divisible by every odd prime other than 5 up to n/2. To realize **both apex values at the same drift**, even with separately chosen start phases, 5 must also divide the drift: an active 5 allows just the all-one middle word and therefore at most one apex. Requiring the whole family including the all-zero word forces every odd prime up to n to divide the common drift. These constraints apply to the physical half-gaps, not to a cap measured after dividing by a dilation.

## Independent finite replay of the phase identity

```js
const primes=[3,5,7,11,13,17,19,23,29];
const mod=(x,p)=>(x%p+p)%p;
for(let r=1;r<=7;r++) for(let c=0;c<=2;c++) for(let w=0;w<1<<r;w++) {
 const n=5*r+c,E=Array.from({length:r},(_,i)=>5*i+2).filter((_,i)=>(w>>i)&1);
 for(const p of primes)for(let s=1;s<p;s++){
  const actual=Array.from({length:p},(_,h)=>h).filter(h=>Array.from({length:n},(_,i)=>i).every(i=>mod(h+s*i+Number(E.includes(i)),p)));
  let target;
  if(p===5)target=E.length===r?[mod(-2*s,p)]:[];
  else if(2*p<=n)target=[];
  else if(p<=n){
   const u=Array.from({length:p},(_,i)=>i).find(i=>s*i%p===1);
   target=E.filter(i=>i>=n-p&&i<p&&!E.some(j=>mod(j-i+u,p)===0)).map(i=>mod(-s*i,p)).sort((a,b)=>a-b);
  }else{if(!actual.length)throw Error("p>n");continue;}
  if(String(actual)!==String(target))throw Error(JSON.stringify({r,c,w,p,s,actual,target}));
 }
}
```
