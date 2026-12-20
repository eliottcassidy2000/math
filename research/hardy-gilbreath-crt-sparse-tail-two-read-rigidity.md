# Two exact ratio reads determine every sufficiently sparse CRT prime tail

The [branch-local thin wall](https://github.com/eliottcassidy2000/abstract-structures/blob/92e0be1007aa7e23490bbe985c62ad10849b12a3/abstract-concepts/gilbreath-crt-thin-upper-wall-from-prime-separation.md) has a rigidity consequence. An optimizing length-23 CRT prime tail beyond the effective separation cutoff is uniquely determined by its two normalized product values R,H. This is an injectivity theorem on the tail, not uniqueness of the optimizer: two optimizing branches of equal mass need not have the same R,H.

## Statement and first differing weight

Use normalized weights z=1/(p−28) for odd primes p, and write R=∏(1−z), H=∏(1−3z). Let the weights decrease, with first weight ≤2^−1024 and successive weights bounded by K z^(4/3), K=2^14. The result holds for any two such finite or summable infinite lists, including the empty list. These hypotheses follow for the optimizer tails in [Shannon's cube-scale separation](https://github.com/eliottcassidy2000/math/blob/3cbceb9af7289b5b5e926522932ab15f25aa194f/research/shannon-gilbreath-crt-cube-scale-effective-roster.md): x=1/(p−27) becomes z=x/(1−x), changing the constant by less than a factor of two at that cutoff.

If R=1 the list is empty. Otherwise let d=1−R. For the first normalized weight a, the rest has mass ≤2K a^(4/3), since each subsequent ratio is at most K a^(1/3)<1/8. Thus a≤d≤a+2K a^(4/3), and in particular 3d/4≤a≤d and d≤2^−1023.

Removing a gives R'=R/(1−a). The affine lower prediction for H is

    L_a(R)=(1−3a)(3R/(1−a)−2).

The residual is (1−3a) times D'=H'−3R'+2 for the remaining tail. If its largest weight is b, then the sum s after b is ≤2K b^(4/3)≤b. The exact recurrence D_new=(1−3z)D+6z(1−R) bounds D' by 6bs+3s²≤18K b^(7/3) (and it is nonnegative). If the remainder is empty the residual is zero. Since b≤K a^(4/3), in either case

    0 ≤ H−L_a(R) ≤ 2^52 d^(28/9) < d³/4.

The exponent 28/9 is essential here: it beats the cubic separation scale below, whereas the ordinary diffuse error on the suffix does not.

For fixed R and a ranging over [3d/4,d], differentiate: dL_a/da=6−6R/(1−a)². Because R−(1−a)²≥d/4 on this interval, the derivative is <−3d/2. Distinct candidate first weights a_1,a_2 have odd denominators p−28 at least two apart, so their difference is at least 2a_1a_2≥(9/8)d². Their affine predictions therefore differ by more than d³. The intervals [L_a(R),L_a(R)+d³/4] are pairwise disjoint. Exactly one candidate is compatible with the two reads if the reads arise from such a tail. In particular different first primes at the same R give H values separated by more than 3d³/4.

Now divide out its two factors and repeat. All assumptions are inherited by the remainder, so any two equal readouts have the same prime in every slot and the same termination status. This gives a bounded candidate window at each slot and a rational separation margin there; it does not provide a uniform finite precision for decoding the whole infinite tail. It is the same distinction as the [named-bit vs XOR toothpick archive](https://github.com/eliottcassidy2000/math/blob/5d7cdd0bf9aa059c263fa3110a78106ae55d8c1e/research/tournament-two-arc-selector-toothpick-contact-code.md): one marginal by itself is not the named contact, but a second read with a strict separation margin can recover it. No claim on consecutive-prime adjacency or equality of optimal branch masses is made.

## Exact check of the local separation arithmetic

These are rational fixtures using adjacent odd denominators, not large-prime or achieved-tail claims.

```js
// Arithmetic replay of the rational wall separation for nearby odd denominators.
const Q=(n,d=1n)=>[n,d],add=([a,b],[c,d])=>[a*d+b*c,b*d],
sub=(a,[c,d])=>add(a,[-c,d]),mul=([a,b],[c,d])=>[a*c,b*d],
div=([a,b],[c,d])=>[a*d,b*c],lt=([a,b],[c,d])=>a*d<c*b,
scale=(n,a)=>mul(Q(n),a),one=Q(1n),two=Q(2n);
const L=(a,R)=>mul(sub(one,scale(3n,a)),sub(scale(3n,div(R,sub(one,a))),two));
let checks=0;
for(let bits of [1025n,1111n,1500n])for(let j=1n;j<80n;j+=2n){
  const p=(1n<<bits)+j, a=Q(1n,p),b=Q(1n,p+2n);
  for(let k of [0n,1n,9n]){
   const d=add(a,Q(k,1n<<(bits+bits/3n))),R=sub(one,d);
   if(lt(b,scale(3n,div(d,Q(4n)))))throw Error("window");
   if(!lt(mul(d,mul(d,d)),sub(L(b,R),L(a,R))))throw Error("wall gap");
   checks++;
  }
}
if(checks!==360)throw Error("count");
```
