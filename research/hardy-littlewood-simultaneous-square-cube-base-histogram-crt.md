# Simultaneous square-base and cube-base histogram mixing

Fix an integer b≥2. Let B=b⁶ be a chunk base and D=lcm(b²−1,b³−1)=(b+1)(b³−1). With k independent uniform variable B-chunks between a fixed nonzero leading prefix and a fixed suffix, let N be the resulting integer. The suffix must be long enough that the prescribed finite list of shifts, including 0 and 2 if desired, never changes the variable chunks. Record the **entire digit histograms in bases b² and b³** of N and of every shifted N. A base-b histogram can be included as well. These records are much coarser than the B-histogram yet must agree jointly, not just in independent projections.

**Theorem.** There are constants c₀,c₁,c₂>0 depending only on b such that every fiber of these records of probability at least exp(−c₀k) satisfies the following. For m coprime to b with log m ≤ c₁ k/log(k+2), put g=gcd(m,D). All residues outside one fixed coset mod g are impossible; on that coset,
```
Pr(N=a mod m | records) = (g/m) (1+O(exp(−c₂ k/(1+log m)))).
```
The constants are independent of the fixed digits and of the shift list as long as every carry stays in the suffix. For bases 4 and 8, the exact forced torsion is mod 21, not mod 63. This extends [the single-histogram CRT law](https://github.com/eliottcassidy2000/math/blob/fbf4449433855ead2fcb53d17de1c1c1c9e1bd66/research/hardy-littlewood-fixed-digit-histograms-marked-crt.md), using [the improved carry-word range](https://github.com/eliottcassidy2000/math/blob/473d07102eaf52975099ed841c25b0b61bd23653/research/hardy-littlewood-histogram-crt-nearly-exponential-moduli.md). No prime weights are used.

## Proof: a two-chunk trade removes the false torsion

Each of the two digit sums determines N modulo its base minus one, so N mod D is fixed. The shift and optional base-b data cannot change this.

First compare the distribution mod G=gcd(m,B−1). Pair off the k variable B-chunks into disjoint adjacent pairs. In each pair make the reversible replacement
```
(1,b)  <-->  (b³,b⁴).
```
These are individual B-digit values, with the first placed in the lower position of the pair. Each is one nonzero b-digit in a six-digit chunk, so it has the same base-b histogram. In base b² the combined nonzero digits on either side are 1 and b (the parity of the exponent), and in base b³ they are likewise 1 and b (the exponent mod three). Leading zeros are padded to the fixed chunk lengths; the fixed prefix makes the total number of suppressed leading zeros constant. This replacement preserves every reported histogram because the shifted N have the same upper chunks. Its change in N, modulo G, is (b³−1)(1+b) = D, times B to the lower position, which is 1 mod G. Both directions are equally likely after conditioning on the orbit of these pair flips.

Under the original product measure each pair is flippable with probability 2/B², independently. A Chernoff bound makes the probability of fewer than a fixed linear number of flippable pairs exp(−Ω_b(k)). Conditioning on a fiber of mass exp(−c₀k) can increase this by at most exp(c₀k); choose c₀ small enough. All characters of Z/G not annihilating D have fixed contraction per flippable pair: their phase is a nontrivial G-th root of unity, and G≤B−1 depends only on b. Inverting the finite Fourier transform shows that given the record, the distribution modulo G is uniform on its coset mod g with exponentially small error. This is the new part: adjacent swaps of two different-value B-digits alone cannot change N mod G.

For the remaining precision, condition further on the exact histogram of the B-chunks. Every reported shifted histogram is a function of this histogram and the constant prefix and suffix, so the conditional B-words are uniform permutations of it. Outside of another exp(−Ω_b(k)) exceptional set, the individual counts of B-digits 0 and 1 are ≥k/(2B). This exception stays exponentially small after fixing the reported fiber. For every typical B-histogram the carry-word theorem gives the relative estimate uniformly on its class mod G, since m/G is in the allowed range. Disintegrate over those histograms: the main point probability is G/m times the probability of the correct class mod G, just computed. The atypical probability contributes exponentially small absolute error, still exponentially small relative error after multiplying by m in this subexponential range. Combining bounds proves the claim.

## Exact examples and scope

At b=2, the nontrivial 63-wheel has three residue lifts above each 21-wheel mark. With suffix 1 (so +2 stays there), two adjacent chunk pairs and a fixed nonzero prefix, the replay produces N residues 8,29,50 mod 63. Each of N and N+2 has exactly the same base-4 and base-8 histograms across the three cases. These are examples of the missing digit mark, not twin-prime witnesses. The same construction moves through the entire quotient (B−1)/D for each b because the difference is exactly D modulo B−1.

The result evaluates the joint **integer** carrier with simultaneous radix histograms and designated CRT roots, after removing the precise forced torsion. [The small-CRT upper-sieve bound](https://github.com/eliottcassidy2000/math/blob/c9873eae392b0a9529e54487fe33eda1bf4661a1/research/hardy-littlewood-two-mark-small-crt-mass-bound.md) shows why this cannot by itself settle the Hardy–Littlewood triangle deficit: the relevant prime-weighted pool still needs control at power-sized products. The result does not extend to multiplicatively independent bases by this method.

## Archive inputs

- [March digit-shift archive](https://github.com/eliottcassidy2000/math/blob/5ba2892ea14535fc2301f78ecc0d3694be9bb222/04-computation/keys_to_universe.py) suggests replacing a shift of one magnitude by a shift of its marked digit position. It supplied the idea of using pure powers, not a prime estimate.
- [August odd-core suffix carry automaton](https://github.com/eliottcassidy2000/math/blob/cb47e3be370e1e18826d663936d5e6b5c6a50bce/01-canon/theorems/THM-4250-odd-core-suffix-lift-automaton-and-density-one-compiler.md) keeps the low-end carry state before compressing high words. Here the fixed suffix is enough because the shifts are bounded and specified; the factorial lift law is not invoked.
- [November Kaprekar common-radix tournament realization](https://github.com/eliottcassidy2000/math/blob/3644a7d0d47355c2e526cea2f65da14e79d0b99f/05-knowledge/results/chanpak_kaprekar_decimal_20261123/EVEN-BASES-THROUGH-16.md) motivates using one shared carrier instead of pretending that independently observed digit strings can be aligned. Here the common carrier is a sixth-power chunk, and no result about Hamilton-path counts follows.
- The [hidden mixed-direction atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/hidden-mixed-direction/README.md) supplies the distinction between separate projections and a common move. The common trade above is explicitly valid in both projections.

## Exact replay

```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
const hist=(x,b,k)=>{
 const H=new Map();
 while(k--){const d=x%b;H.set(d,(H.get(d)??0)+1);x/=b;}
 return [...H].sort((a,b)=>a[0]<b[0]?-1:1).map(([d,c])=>d+":"+c).join();
};
let checks=0;
for(let r=2n;r<=12n;r++){
 const B=r**6n,D=(r+1n)*(r**3n-1n),G=B-1n;
 const x=1n+r*B,y=r**3n+r**4n*B;
 if(gcd(y-x,G)!==D)throw Error("forced modulus");
 for(const t of [1n,2n,3n]){
  const b=r**t,k=Number(12n/t);
  if(hist(x,b,k)!==hist(y,b,k))throw Error("histogram");checks++;
 }
 const q=G/D,L=Number(q);
 for(const g of [D,G]){const S=new Set();
  for(let j=0;j<L;j++)S.add(String((x*BigInt(L)+BigInt(j)*(y-x))%g));
  if(S.size!==(g===D?1:L))throw Error("coset");checks++;
 }
}
const B=64n,x=129n,y=1032n;
const N=[x+B**2n*x,y+B**2n*x,y+B**2n*y].map(n=>B**5n+n*B+1n);
for(const h of [0n,2n])for(const [b,k] of [[4n,18],[8n,12]]){
const vals=N.map(x=>hist(x+h,b,k));if(new Set(vals).size!==1)throw Error("shifted histograms");checks++;
}
console.log(JSON.stringify({checks,example:N.map(n=>[String(n),Number(n%63n),Number((n+2n)%63n)])}));
```
