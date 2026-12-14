# Depth-two Gilbreath strips have an exact quadratic wheel palette

The [first-row prime trap screen](https://github.com/eliottcassidy2000/math/blob/045c805a48796ed32bab01d21d6d812033d62aa2/research/gilbreath_five_tilings_and_prime_first_row_screen_20261214.md) makes the source positions an arithmetic progression modulo the odd wheel factors. Here is what replaces that screen one row deeper, even before any winner signs change.

Let x_j be strictly increasing odd source positions, g_j=(x_(j+1)−x_j)/2 the half-gaps, and assume g_(j+1)>g_j throughout the strip. Write h_j=g_(j+1)−g_j, so the depth-two strip is |h_(j+1)−h_j|. Suppose its entries are in {0,d}. Fix an odd prime p|d. The h_j are all equal to some H modulo p; consequently the source positions satisfy
```
x_j = x_0 + 2g_0 j + H j(j−1) (mod p).
```
If the source run covers at least p positions and all its positions are coprime to p, the displayed polynomial must have no roots in F_p. This applies to prime inputs larger than p, but the calculation only uses coprimality.

**Exact palette.** The constant polynomials permit p−1 states. Linear nonconstant polynomials permit none. For quadratic a j²+b j+c the discriminant b²−4ac must be a nonsquare (zero is excluded). There are p(p−1)²/2 quadratic states: choose a≠0, any b, and any of the (p−1)/2 nonsquares, which determines c uniquely. Each state is in bijection with the marked initial color (x_0,g_0,H), since 2 is invertible. For squarefree odd d the joint palette has the product of these local counts as soon as the run covers one full index period at each factor. This is a sharp residue screen, not an integer cap or a prime-occurrence count.

**Every binary strip survives the wheel.** Choose any admissible local palette at each prime dividing d. Pick odd positive x_0 and positive g_0,H with these colors by CRT. Given any finite or infinite 0–1 word e, extend it by zeros if necessary and set
```
x_(j+1) = x_j + 2g_j,
g_(j+1) = g_j + h_j,
h_(j+1) = h_j + d e_j,     h_0=H.
```
All gaps stay positive and strictly increasing, and the exact depth-two strip is d e_j. The CRT colors force gcd(x_j,d)=1 at every index. For example d=15 and (x_0,g_0,H)=(11,1,2) give x_j≡2j²+11 mod 15; it has no root modulo 3 or 5, but g_0=1 is a unit at both primes. Blanks and hot cells can occur in any order. This is the strict-right first-row chamber, so the new ambiguity is not due to swapping signs. A model that keeps only these wheel primes and the depth-two strip cannot force their divisibility into the half-gaps as at depth one. This construction does not keep any uniform gap cap, certify primality, or address consecutiveness among primes. Also it does not classify mixed first-row chambers.

In the modular multiplication table the test reads whether the discriminant lies in the image of the diagonal u↦u·u. Thus the useful odd-wheel color is a marked *quadratic* residue state, not merely the orange bit or the power of two dividing the amplitude. The distinction transfers the first-row trap problem to a small exact residue palette without transferring any primality claim.

Replay: 82,142 quadratic coefficient triples across the first ten odd primes, and all 256 length-eight binary strips modulo 15.
```js
function mod(a,p){return (a%p+p)%p}
let checks=0;
for(const p of [3,5,7,11,13,17,19,23,29,31]){
 let count=0;
 for(let a=0;a<p;a++) for(let b=0;b<p;b++) for(let c=0;c<p;c++){
  let root=false;
  for(let n=0;n<p;n++) if(mod(a*n*n+b*n+c,p)===0){root=true;break}
  count+=Number(!root); checks++;
 }
 if(count!==(p-1)+p*(p-1)**2/2) throw Error(p);
}
let words=0;
for(let mask=0;mask<256;mask++){
 // d=15, x_n baseline 2n²+5 mod 3 and 2n²+1 mod 5.
 // Choose x_0=11; mod 3: 2, mod 5: 1. 2n²+11 is rootless at both.
 let x=11,g=1,h=2;
 for(let j=0;j<8;j++){
  const b=(mask>>j)&1,nx=x+2*g,ng=g+h,nh=h+15*b;
  if(x%3===0||x%5===0||g<=0||h<=0||Math.abs(nh-h)!==15*b)throw Error(mask);
  [x,g,h]=[nx,ng,nh];
 }
 words++;
}
console.log({checks,words});
```
