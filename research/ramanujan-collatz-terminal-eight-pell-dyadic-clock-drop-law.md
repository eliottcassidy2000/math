# The terminal-eight square-shift Pell family has a full dyadic clock

On the [sharp 32-step square-rival progression](https://github.com/eliottcassidy2000/math/blob/4b271e91ba35cddaae603423df46fe8423d603bf/research/collatz-terminal-odd-square-shift-sharp-32-and-rearranged-inverse-budget.md), keep (n+1) square and the smaller rival square, not a raw square chord. The original seed has fourteen odds and eight cooling halvings. Let y_j be the odd terminal landing on the j-th lift in the exhibited progression. Then
```
y_j ≡ 3 (mod 4),      v₂(y_(j+h)−y_j)=2+v₂(h)  (h>0).
```
So the lifts run through **every** terminal odd address congruent to 3 mod4, with exactly one phase for each such address modulo any power of 2. It follows that first-drop waiting is unbounded on this single progression. Yet the proportion of lift indices still waiting after s post-landing shortcuts decays exponentially as s grows. These statements concern the progressions, not arbitrary Collatz convergence.

## Exact phase transfer

The source uses X+Y√3=(96−33√3)(2+√3)^(2659184+j·28311552), with v_j=X/4096 odd, Y odd and y_j=(3^14 v_j²−1)/256. Let a+b√3=(2+√3)^28311552. Modular powering gives v₂(b)=21 and a≡1 mod4. For h>0, if a_h+b_h√3=(a+b√3)^h then
```
v₂(b_h)=21+v₂(h),     v₂(a_h−1)=2v₂(b_h)−1.
```
The odd-exponent assertion follows by the binomial expansion, doubling uses b_(2h)=2a_h b_h, and the second formula is the norm identity with v₂(a_h+1)=1. Thus in X_(j+h)−X_j=(a_h−1)X_j+3b_hY_j the second term has uniquely smaller valuation. Dividing by 4096 gives v₂(v_(j+h)−v_j)=9+v₂(h); multiplying by v_(j+h)+v_j, which has valuation one, then dividing by 256 gives the stated transfer. The initial residue v_0≡93 mod512 gives y_0≡3 mod4. The valuation identity proves bijectivity modulo every 2^L on a complete residue system of j modulo 2^(L−2).

## Consequences for first passage

For any L≥2 choose y_j≡−1 mod2^L. Its next L shortcuts are odd, strictly increasing on positive integers. The chosen congruence holds on one full exponent class modulo 2^(L−2), so there are infinitely many such delays with both original square marks unchanged. This is a separate family from the [fourteen-odd raw-chord progression with unbounded waiting](https://github.com/eliottcassidy2000/math/blob/66a86e5f81bde9781522497bac3a6fbe015a93e1/research/littlewood-collatz-fourteen-odd-pell-unbounded-first-drop-wait.md).

For a fixed finite s, the parity-word bijection modulo 2^s makes the first two letters 11 and every remaining suffix equally frequent over lift indices. At a fixed prefix the ratio to the original seed tends, on each corresponding lift class, to ρ times its shortcut slope, with ρ=3^14/2^22. This never equals 1: powers of 3 and powers of 2 cannot balance. Consequently the limiting distribution of first-drop words at each finite horizon is exactly that of the slope crossing, with two forced odds and then fair independent parity letters. The earliest possible first drop is after four post-landing steps, on 1100, with limiting frequency 1/4. No first drop is possible sooner: even the minimum slope after either forced pair and then one step exceeds 1, and the affine constant in the comparison with n is positive.

For s≥2 a path with no drop must have final slope at least 1 in this limiting model. Apply Markov's inequality to its square root:
```
lim_(J→∞) #{0≤j<J : no drop by post-landing step s}/J
 ≤ (3/2) sqrt(ρ) · ((sqrt(3/2)+sqrt(1/2))/2)^(s−2).
```
The base is <1, so indices with an infinite wait have upper density zero in this family. This neither shows every indexed lift drops nor supplies a bound on its individual drop time. It is an exact address version of the first-passage distinction in the [right-edge inverse atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/fold-right-edge-preimages-and-addressed-bit-audits.md).

```js
const M=2n**24n;
function mul([a,b],[c,d]){return [(a*c+3n*b*d)%M,(a*d+b*c)%M];}
function pw(j){let a=[2n,1n],b=[1n,0n];while(j){if(j&1n)b=mul(b,a);a=mul(a,a);j>>=1n;}return b;}
const [a,b]=pw(28311552n),[x,y]=mul([96n,M-33n],pw(2659184n));
if(a%4n!==1n||b%2n**22n!==2n**21n||y%2n!==1n||x%4096n||
 (x/4096n)%512n!==93n||3n**14n*93n**2n%1024n!==769n)throw Error("phase");
```
