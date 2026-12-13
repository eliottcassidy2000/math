# From a binary gate to a finite Gilbreath strip: submask cooling budget

The [marked all-width K4 inverse](https://github.com/eliottcassidy2000/abstract-structures/blob/37d2053dff357de76e1c29bc5491c8eb5ec07354/abstract-concepts/gilbreath-four-vertex-all-width-contact-inverse.md) normally prices a hidden contact. Use the same inverse instead to count the actual binary driver ticks available to cool the next integer column. This is the transport step after the [prime-gap local reset](https://github.com/eliottcassidy2000/math/commit/8b0bd7d0ea967b200395139f3e3346f298d8c52a), with a strictly stronger hypothesis than one local reset.

Let x_0(t) be a binary right boundary, and update r columns to its left simultaneously by x_j(t+1)=|x_j(t)−x_(j−1)(t)|. Suppose all initial heights lie in [0,H], H≥2. Put w(j)=2^popcount(j). If the boundary stays binary through a time window containing
```
B(H,r) = (H−2) sum_{0≤j<r} w(j) + r(r+1)/2
```
ones, then the entire strip is binary by the end of that window, and remains so for as long as the boundary stays binary. In particular a binary boundary with infinitely many ones eventually cools every fixed finite strip. The cap is preserved because differences of two heights in [0,H] lie in [0,H].

**Proof.** Start a stage once the first j columns are permanently binary under the current binary driving. The marked K4 comparison is the ordered pair XOR, so x_(j−1)(t)=x_j(t) XOR x_j(t+1). Iterating in the registered time slots gives x_0(t) as the XOR of x_j(t+a) for a a binary submask of j. (The factors are one shift gate for each nonzero binary digit of j.) Every one of the boundary in slots T through s−1 must therefore be charged to a one of x_j in slots T through s+j−1, and each x_j one pays for at most w(j) charges. Take s as soon as the boundary prefix has (H−2)w(j)+1 ones. It follows that x_j supplies at least H−1 ones by time s+j−1. While x_(j+1)>1 each such tick decreases it by one, and binary height is invariant once attained. Thus the next stage starts by s+j. At most j extra boundary ones were spent in the j padding slots. Summing the stage costs proves the formula: if the above many ones occur in a finite window, at stage j there are at least j further slots after its prefix threshold, so the padding fits even if all later boundary ticks in the window are ones.

**Sharp density factor, not a claim of sharp total budget.** In an already binary strip, the lower asymptotic density of ones at level j is at least the lower boundary density divided by w(j). Equality is possible: choose x_j to be one periodic pulse with period P>j and define the earlier columns by successive registered XOR differences. The w(j) shifted pulses have distinct phases modulo P, so the boundary density is exactly w(j)/P while x_j has density 1/P. This is the same submask footprint as a singleton omitted flag, but it controls persistence rather than query complexity. At r=2^m the cap-dependent sum is exactly 3^m by choosing the binary digits independently. For example at H=5 and r=4 the sufficient count is 3·9+10=37.

**What remains for primes.** A one-time reset is insufficient. To apply the lemma one must certify an actual prime-gap right boundary stays binary for the needed window and carries this many ones, and control the cap of the strip being crossed. A positive lower bound on all fixed-width windows is not claimed. All 479,232 synthetic replays below passed (88,762 above threshold).

```javascript
const w = j => {let n=1; for(;j;j&=j-1)n*=2; return n};
let cases=0, above=0;
for(let H=2;H<=4;H++)for(let r=1;r<=4;r++){
  let B=0; for(let j=0;j<r;j++)B+=(H-2)*w(j)+1+j;
  if(B>11)continue;
  for(let a=0;a<(H+1)**r;a++)for(let z=0;z<2048;z++){
    let state=[], n=a, count=0;
    for(let j=0;j<r;j++){state.push(n%(H+1)); n=Math.floor(n/(H+1))}
    for(let t=0;t<11;t++){
      let bit=(z>>t)&1; count+=bit;
      for(let j=0;j<r;j++){
        let old=state[j]; state[j]=Math.abs(old-bit); bit=old;
      }
    }
    cases++;
    if(count>=B){above++;if(state.some(x=>x>1))throw Error([H,r,a,z])}
  }
}
if(cases!==479232 || above!==88762)throw Error([cases,above]);
```
