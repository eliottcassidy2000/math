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

## Exact least common drift for the entire adaptive family

Use the adaptive collar c=(0,2,1,0)[r mod 4], let n=5r+c, and let Q be the product of the odd primes through n. The least wheel-admissible drift shared by *all* choices is either Q or 2Q. The exceptional rule is exact: take 2Q iff n+1 is prime and the least positive inverse of Q modulo n+1 is 3 mod 5.

Indeed the all-zero word forces Q. The union of offsets, after dividing by an active slope, consists of the interval [0,n−1] and the raised marks 2+5j+s⁻¹, 0≤j<r. If an odd p≥n+2 is active, the baseline leaves at least two consecutive holes. The raised marks cannot occupy consecutive residues. For two of them the separation is 5h, |h|≤r−1; since p≥5r+2, this cannot be ±1 modulo p. So every such prime always passes. When p=n+1 is prime, the adaptive length forces r≡0 mod 4, c=0 and p≡1 mod 5. The only hole is p−1; it is filled exactly when the least positive s⁻¹ lies in {3,8,…,p−3}. This gives the rule for Q. When it fails, the least positive inverse of 2Q is either u/2 or (u+p)/2, where u=Q⁻¹ mod p. Those have residues 4 or 2 mod 5, respectively, so 2Q passes. The rule already switches at r=104 (n=520, p=521); it does not assert that the switch occurs infinitely often.

The formula is for the common starting wheel. Dickson would realize all choices at that drift and a single phase, separately assigning composite guards away from the base wheel. No claim of actual attainment at the minimum is made.
