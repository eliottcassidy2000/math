# Partial residue panels give permanent, weighted right-edge driver bounds

The [constant-block dyadic bands](https://github.com/eliottcassidy2000/math/blob/ffaaf830b6aa86305d9a6cc23fc1b014eaefd239/research/gilbreath_effective_binary_driver_mass_two_k_dyadic_bands_20261214.md) and [lowest-bit bands](https://github.com/eliottcassidy2000/math/blob/c29837eac0cc80a60bb2a98ba66db6e873180176/research/gilbreath_right_edge_parity_mass_diverges_by_shiu_digit_bands_20261214.md) use clean monochromatic rectangles. One can instead use partially filled panels, with no assumption of constant runs, and certify past-the-end bounds using all the observed conflicts.

In a band [s,R), use any supplied prime-label bits at indices 0<=i<2^R (missing entries can simply be ignored). Let Q=2^s. For a cut v between indices or at either end, call a residue a mod Q *conflicting* if it contains two supplied opposite bits on one common side of v. Let delta(s,R) be the minimum, over all cuts, of the fraction of conflicting residues. Then for any pairwise disjoint band set and any horizon at or beyond every supplied index,

    #nonzero paid drivers > (sum delta(s,R))/2     if the sum is positive.

To prove it, write the reversed Pascal representation at the horizon N as XOR of submask tests in the address N−i; k=0 is a constant and omitted from the price. At the actual borrow threshold v=N mod 2^R, both members of each conflicting pair have the same higher address bits, and their submask arguments agree on the low s bits. An uncharged mask, having no bit in the band [s,R), cannot distinguish them. Thus every conflicting low residue must lie in the union of the charged masks' lower-submask sets. Those sets have respective measure 2^(−popcount(k mod 2^s)) on the low residues. Each mask's total measure charged over consecutively ordered disjoint bands is strictly less than 2, by geometric decay after each charge. Summing gives the strict bound. There is no independence assertion and the panel never asks us to guess the actual borrow threshold.

This complements the lowest-bit approach: the latter gets a full certificate if the specific zero address is conflicting; here conflict anywhere is useful but pays only its measure. The statistic depends on located same-residue pairs, not frequencies of short words in the input tape. Two consecutive bits per band can accumulate a nontrivial certificate even without long constant strings.

## Exact finite calculation

Sweep the cut from left to right. For each low residue store its counts of the two bits on both sides; crossing an index changes just one conflict indicator. This computes delta in O(2^R+2^s) operations for a complete panel. A standard interval DP over bit positions chooses disjoint bands of maximum total weight. With the first 262,144 odd primes (last 3,681,149), the reported maximum over bands up to bit 18 is 6.45892333984375, attained by the nine adjacent two-bit bands. Thus these indices alone certify **at least four paid drivers at every later depth**, without a larger prime sieve or eventual compactness. The large bands' minimum conflict fractions approach roughly .75 in this check; a positive uniform lower bound for a comparable infinite family of disjoint panels would improve the log-star estimate to a logarithmic lower bound. The finite calculation does not establish that hypothesis or a bound that can cover all actual next gaps.

```js
function primeBits(limit){
 const c=new Uint8Array(limit+1),p=[],bits=[];
 for(let j=2;j*j<=limit;j++)if(!c[j])for(let i=j*j;i<=limit;i+=j)c[i]=1;
 for(let i=3;i<=limit;i+=2)if(!c[i]){p.push(i);bits.push((i>>1)&1);}
 return {p,bits};
}
function panel(bits,s,R){
 const Q=2**s,U=Math.min(2**R,bits.length);const A=new Int32Array(2*Q),B=new Int32Array(2*Q);
 for(let i=0;i<U;i++)B[2*(i%Q)+bits[i]]++;
 const hit=j=> +(A[j]>0&&A[j+1]>0||B[j]>0&&B[j+1]>0);
 let now=0;for(let j=0;j<2*Q;j+=2)now+=hit(j);let mn=now,cut=-1;
 for(let i=0;i<U;i++){
  const j=2*(i%Q),b=bits[i],prev=hit(j);
  B[j+b]--;A[j+b]++;now+=hit(j)-prev;
  if(now<mn){mn=now;cut=i;}
 }
 return {s,R,U,mn,cut,d:mn/Q};
}
function best(bits){
 const Rmax=Math.floor(Math.log2(bits.length)),D=Array(Rmax+1).fill(0), paths=Array.from({length:Rmax+1},()=>[]);
 for(let r=1;r<=Rmax;r++){
  D[r]=D[r-1];paths[r]=paths[r-1];
  for(let s=0;s<r;s++){let a=panel(bits,s,r);if(D[s]+a.d>D[r]){D[r]=D[s]+a.d;paths[r]=[...paths[s],a];}}
 }
 return {D,paths:paths.at(-1)};
}
const {bits,p}=primeBits(4000000),y=best(bits);
if(p[262143]!==3681149||y.D[18]!==6.45892333984375||y.paths.length!==9)throw Error("panel census");
```
