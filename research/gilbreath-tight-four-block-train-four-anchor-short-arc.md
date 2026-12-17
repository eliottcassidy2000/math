# Four anchors suffice for the short-arc sieve of a repeated tight block

The [exact three-copy period](https://github.com/eliottcassidy2000/math/blob/1f77fecd30947a4daef31ecc3455ea060d25d6d9/research/gilbreath-cap8-tight-four-block-exact-three-copy-period.md) uses the 164 occupied sites of the fixed tight four-window block. For many equal-step copies, the single-word [short-arc theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/9ae5b85ce09285884f438843a31e38a8f89c85e8/research/gilbreath-cap8-equal-train-exact-primorial-cutoff.md) can still be applied even though the four words are far apart: lift inside each word separately, then test whether their four starts fit in the remaining arc.

## Exact four-anchor test

Work in half-coordinates at an odd prime p. Let k be the number of copies and let s=p−k−1≥0. For a nonzero step, write m for the least signed representative of the inverse half-step modulo p. Each of the four words has half-span 94, maximum adjacent gap 4, and at least one adjacent gap 1. The starts of the fixed tight block in half-coordinates are

    A = {0, 16434323115, 81771179700, 509573469405}.

If p>5s, a nonzero half-step is locally admissible **exactly** when

    94|m| + p − largest_circular_gap(m A mod p) ≤ s.

In particular only 2 floor(s/94) signed reciprocal candidates need examination, and only four residues are sorted for each candidate. A zero step residue always passes since the base block is admissible.

The large-gap test for equal translates says a nonzero step passes iff the dilated block fits in an arc of integer length s. In such an arc, its gap-1 pair supplies a lift m with |m|≤s. Every adjacent difference within each word is congruent to g m with g≤4. The lifted adjacent difference differs from g m by at most 5s<p, so is exactly g m. Each word therefore starts a monotone segment of length 94|m|. For m>0 the four starts must all lie in the portion of the common arc ending 94m before its right endpoint; for m<0 the same length is removed on the left. Conversely placing all starts in an arc shortened by 94|m| lets every word fit in the full arc. The minimal length of an arc holding the starts is p minus their largest circular gap, proving the test. There is no assumption concerning the enormous distances between words.

For k=1,000, all **36** primes k<p<5(k+1)/4 are compulsory (even beyond the single-word primorial). For k=10,000, **251 of 263** are compulsory and the first that allows a nonzero step is 11,399. For k=100,000, **1,516 of 2,142** are compulsory and the first exception is 106,277. These are local prime factors of every step in the fixed-block grammar, not minimum periods or prime realizations.

## Eventual compulsory gcd for an arbitrary primitive block

Here is a separate global short-arc statement. Let a fixed admissible set of integer offsets have difference gcd 1, normalized endpoints 0,H and adjacent gaps g_i of maximum h. Choose integer b_i with Σb_i g_i=1 and let B=Σ|b_i|. For s=p−k−1≥0 and (hB+1)s<p, the only permitted nonzero inverse steps are

    m ≡ ±1, …, ±floor(s/H) mod p.

In a common lifted arc, each adjacent difference has absolute value ≤s. The indicated integer combination of those lifted differences gives a representative m₀ of the reciprocal with |m₀|≤Bs. Comparing every adjacent lift to g_i m₀ gives a difference bounded by (hB+1)s<p, hence zero. Summing yields H|m₀|≤s. The converse uses the literal small integer dilation. The listed residues are distinct since s<p/2. In particular for k≥hB(H−1), the compulsory primes are **exactly** p≤k+H: in the boundary strip s≤H−1 there are no nonzero solutions, and for p>k+H the unit reciprocal works. CRT proves this is the squarefree gcd of all admissible steps: choose zero at the other primes up through k times the number of marked sites; at a compulsory prime fix D≡p mod p² to show its square is not forced. Larger primes cannot be covered. These are existence arguments for modular steps, not size bounds for their least positive representative.

For the tight four-window block in half-coordinates, a gap 1 allows B=1, H=509573469499, and h=427802289611. Hence for k≥217996696976265470785278 the gcd in full coordinates is exactly the primorial through k+509573469499. The parity prime 2 is forced directly in full coordinates. This large sufficient cutoff is not needed for the four-anchor test, which already works throughout p>5s for modest k.

## Replay

```js
function critical(k){
  const starts=[0,16434323115,81771179700,509573469405];
  const by=[];
  const lim=Math.ceil(5*(k+1)/4)-1, prime=new Uint8Array(lim+1);
  for(let p=2;p*p<=lim;p++)if(!prime[p])for(let v=p*p;v<=lim;v+=p)prime[v]=1;
  for(let p=k+1;p<=lim;p++){
    if(prime[p])continue;
    const h=p-k-1;
    let count=0;
    for(let m=1;m<=Math.floor(h/94);m++){
       const q=starts.map(x=>(x%p)*m%p).sort((a,b)=>a-b);
       const g=Math.max(p+q[0]-q[3],q[1]-q[0],q[2]-q[1],q[3]-q[2]);
       if(p-g+94*m<=h)count+=2;
    }
    by.push([p,count]);
  }
  return {total:by.length, forced:by.filter(x=>!x[1]).length, first:by.find(x=>x[1]), largest:by.reduce((a,b)=>a[1]>=b[1]?a:b,[-1,-1]), last:by.at(-1)};
}
for (const k of [1000,10000,100000]) console.log(k,critical(k));
```

The four-start formula was independently compared with all 164 offsets for each of 40,370 nonzero reciprocals over primes in the short-arc strip at k=1,000, with no mismatch. The short-arc result is about a fixed train with prescribed offsets; it is separate from arbitrary many-window packings and from occurrence among consecutive primes.
