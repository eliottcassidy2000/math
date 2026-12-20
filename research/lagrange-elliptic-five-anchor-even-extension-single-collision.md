# The five-anchor prime-field recipe has one real collision on large square fields

The [five-anchor recipe](https://github.com/eliottcassidy2000/math/blob/002fea62a86ec0a0f77815681a49fad477e87ec3/research/hadamard-elliptic-five-field-dependent-anchors-all-primes.md) uses masks (0,13,19) on transitive anchors. It decodes the signed trace and rational root count on large prime fields and some odd extensions. On **every q=s² with s=p^m≥11 and p≥7**, its output on the possible (root count, trace) pairs has exactly one double value. This is a result about that recipe, not a lower bound against a different five-anchor wiring.

Let ε=±1 be the unique sign with εs≡1 mod 3, and as in the recipe write t for the *negative* Frobenius trace. The one collision is between
```
(r,t) = (0,(εs−4)/3),  (1,(5εs−5)/3).
```
In particular **one bit of trace parity** repairs the decoder uniformly in this range. The three-root class is already in a separate band.

## Sharpness and realization

For any fixed number of roots r, the recipe's square term has no opposite-sign partner since 3(t+t')=−2(r+4) is impossible. The separated r=3 band remains valid at q≥121 by the source's Hasse estimate. For a zero-root/one-root collision set X=3t+4 and Y=3t'+5. They are both odd and the condition is Y²−X²=24q. Thus u=(Y−X)/2 and v=(Y+X)/2 have uv=6p^(2m) and absolute values ≤6s+9/2 < ps. Each has p-adic valuation at most m, hence exactly m. Dividing by s gives a same-sign factorization of 6. The pair 1,6 (in either order) would give |Y|=7s>6s+5, impossible. The other pair gives |X|=s and |Y|=5s. The congruences X≡1 and Y≡2 mod 3 force X=εs and Y=5εs, giving the claimed pair. Conversely it passes all the Hasse and parity checks, and its triangle counts coincide by that equation.

Both traces are prime to p: the negative traces reduce to −4/3 and −5/3 mod p respectively. [Voloch's theorem for the ordinary case](https://www.numdam.org/item/BSMF_1988__116_4_455_0/) guarantees an elliptic curve with cyclic rational point group at each of these orders. The first order is odd, giving zero rational roots; the second is even and cyclic, giving exactly one rational root. Hence the collision is realized by curves, not just a Hasse-band possibility.

For a direct small example, let ω²=2 over F11. Over F121 the curves
```
y² = x³ + x + 5 + 4ω       (r=0, trace +5; 58 squares, 63 nonsquares)
y² = x³ + ωx + 7 + ω       (r=1, trace +20; 50 squares, 70 nonsquares)
```
are nonsingular and each gives 5,607 triangles above the internal baselines in this board. Counting points over F121 already verifies the obstruction without using the group-realization theorem.

## Odd extensions: the sharp characteristic cutoff for this five-anchor wiring

Let q=p·s² with s=p^m, m≥1, p≥7. The same recipe has no collision for p≥23, and exactly one for p∈{7,11,13,17,19}. Thus the characteristic threshold for all odd extension degrees greater than one is 23 within this range. This parallels [the separate three-anchor valuation result](https://github.com/eliottcassidy2000/math/blob/7d681e140294a6c3875c440550ab4858d3ec92b1/research/shannon-elliptic-three-anchor-exact-prime-power-collisions.md), but the factor target here is 6q.

Use u,v as above. Each has absolute value at most 6s√p+9/2 < p²s, hence v_p(u),v_p(v) ≤m+1 and together they sum to 2m+1. After dividing by s, the absolute factor pairs of 6p have one factor divisible by p. For p≥7 their sums start at p+6 and 2p+3, all later sums larger. But 2p+3>6√p+5/s, so Hasse excludes every pair except p,6. Also p+6>6√p+5/s for p≥23 (check p=23 with s≥p, then monotonicity), excluding the last pair.

For p=7,11,13,17,19 the p,6 pair yields
```
Y = σ(p+6)s,    X = −σ(p−6)s,    σps ≡ 2 (mod 3).
(r,t) = (0,(X−4)/3),  (1,(Y−5)/3).
```
The inequalities (p+6)s+5 ≤ 6s√p and (p−6)s+4 ≤ 6s√p for these five primes (using s≥p) put both in the Hasse interval for either sign. The mod-3 conditions select the displayed relative sign and the parities are automatic. As in the square case, both traces are ordinary and [Voloch's cyclic realization theorem](https://www.numdam.org/item/BSMF_1988__116_4_455_0/) supplies the required root counts. The other same-output cases remain excluded by the same within-class and three-root-band arguments. Characteristic 3 or 5 is not treated here.

## Reproducible check

```js
const p=11,q=121,m=x=>((x%p)+p)%p;
const add=(x,y)=>m(x%p+y%p)+p*m((x/p|0)+(y/p|0));
const mul=(x,y)=>{
 const [a,b,c,d]=[x%p,x/p|0,y%p,y/p|0];
 return m(a*c+2*b*d)+p*m(a*d+b*c);
};
const pow=(x,k)=>{let y=1;while(k--)y=mul(y,x);return y;};
const chi=new Int8Array(q).fill(-1);chi[0]=0;
for(let x=1;x<q;x++)chi[pow(x,2)]=1;
for(const [a,b,r0,t0] of [[1,49,0,-5],[11,18,1,-20]]){
 if(!add(mul(4,pow(a,3)),mul(5,pow(b,2))))throw Error("singular");
 let r=0,t=0;
 for(let x=0;x<q;x++){const c=chi[add(add(pow(x,3),mul(a,x)),b)];r+=(c===0);t+=c;}
 const k=(q-r+t)/2,l=q-r-k;
 if(r!==r0||t!==t0||3*k*l+3*k*r+4*l*r+4*l+4*r!==11214)throw Error("mismatch");
}
```

This neither settles alternative recipes over even extensions nor reconstructs rational rank.
