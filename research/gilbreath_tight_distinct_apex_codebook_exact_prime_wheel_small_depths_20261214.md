# The first admissible tight codebook with distinct apices

A tight codebook combines the smallest seed bank in one class, the minimum total driver, all 2^r strict sign histories, and pairwise distinct terminal heights. This adds prime-offset admissibility to [the tight apex theorem](https://github.com/eliottcassidy2000/math/commit/7d93988f1e571438351db10362cde2f5147c2444) and [Ramanujan's classification of minimum drivers](https://github.com/eliottcassidy2000/math/blob/cb4ad9b1be2b8c8fa83459dcecf6b8002566489d/research/ramanujan_gilbreath_minimum_driver_all_traces_and_apex_subset_sums.md). Unlike [the unperturbed geometric wheel](https://github.com/eliottcassidy2000/math/blob/13e878f8be1a0e1d24378c162bc7cb8f9ac481a9/research/gilbreath_geometric_codebook_exact_primitive_root_prime_palette_20261214.md), requiring distinct apices forces internal perturbations.

**Result.** For depths 2≤r≤10, the least modulus M admitting a tight codebook with **every** word locally admissible as a prime-offset packet is 2^r+1 at odd r and 2^r+3 at even r. The even-depth lower bound holds at **every even r≥2**. This is admissibility, not an unconditional prime tuple theorem.

## Why the first integer-optimal odd modulus fails in even depth

Put m=2^(r−1). The tight classification writes
```
b_0 = a+(m−1)M+1+E,
b_j = 2^(r−1−j)M−e_j,   j=1,…,r−1,
e_j≥0,   E=sum e_j ≤ floor((M−2)/2).
```
The last sibling cuts have offsets 1+2s where s runs through the subset sums of e_j. At the first possible odd modulus M=2m+1, pairwise distinct apices require m distinct subset sums, thus E≥m−1; the tight budget gives E≤m−1. They therefore fill [0,m−1], and the e_j must be a permutation of 1,2,…,2^(r−2) in powers of two: order the weights increasingly, and at every step the next weight must be both at least the first unrepresented sum (no duplicates) and at most it (no holes).

If r is even, M=2^r+1≡−1 mod 3. Since M is a unit, the seeds x_t=a+tM run through all three residues. For every packet to be admissible mod 3 the right suffix offsets must occupy at most one residue: if they occupy two then some seed makes the initial prime occupy the missing residue; three are already forbidden. Thus every right gap, and by integral Pascal inversion every b_j, must be zero mod 3. For j≥1 this would require e_j≡M2^(r−1−j)≡(−1)^j. There are r/2 odd indices j but only r/2−1 powers congruent to −1 in the forced weight permutation. Impossible. Also the next modulus 2^r+2 is even, and its M/2 terminal alphabet cap is below 2^r. This proves the stated infinite lower bound.

## Exact finite witnesses through depth ten
Use e_j=2^(j−1) (in increasing order), the advertised M and the following least-positive seed representatives (listed in order of depth 2,…,10, not asserted minimal a):
```
3, 3, 3, 3, 12, 12, 3, 24, 42.
```
The replay checks every packet, all sign words, all terminal heights, total driver and every prime p≤r+2 (larger primes are automatic by the number of offsets). For all packets the labels have the same positionwise residues modulo 2M. At primes dividing M, the available starting residue is identical across packets, so one common starting CRT class mod 2M can be chosen. As in the geometric wheel, use a separate large prime for each unwanted position and then Dickson to realize each admissible packet as a consecutive-prime block. Without Dickson this proves exactly the local admissibility and the integer tape properties.

```js
const seedA=[3,3,3,3,12,12,3,24,42];
let cases=0,words=0;
for(let r=2;r<=10;r++){
 const M=2**r+(r%2?1:3),m=2**(r-1),a=seedA[r-2];
 const b=[a+(m-1)*M+m,...Array.from({length:r-1},(_,i)=>2**(r-2-i)*M-2**i)];
 const g=b.map((_,i)=>{let c=1,v=0;for(let j=0;j<=i;j++){v+=c*b[j];c=c*(i-j)/(j+1);}return v});
 const sig=new Set(),h=new Set();
 for(let t=0;t<2*m;t++){
  const seed=a+M*t;let y=seed,s='';
  for(const d of b){y-=d;if(!y)throw Error('tie');s+=y>0?'+':'-';y=Math.abs(y);}
  sig.add(s);h.add(y);
  const off=[0,2*seed];for(const d of g)off.push(off.at(-1)+2*d);
  for(let p=2;p<=r+2;p++)if(Array.from({length:p-2},(_,j)=>j+2).every(j=>p%j))
   if(new Set(off.map(q=>q%p)).size===p)throw Error([r,M,a,t,p,off]);
  words++;
 }
 if(sig.size!==2*m||h.size!==2*m||b.reduce((s,x)=>s+x,0)!==a+(2*m-2)*M+1)throw Error([r,M,a,b,g]);
 cases++;
}
console.log({cases,words});
```
