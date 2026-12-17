# A shared-carry cancellation makes the ternary turn-packet rank exactly six

The [alternating packet](https://github.com/eliottcassidy2000/math/blob/558009a84e4013fa9b1d247883994e5bb8031873/research/gilbreath-prime2-periodic-turn-rank-and-ternary-alternating-packet.md) and the [two-endpoint identity for odd length](https://github.com/eliottcassidy2000/math/blob/59af3dcee510e8c511638c8ec3f133ae3b496bf2/research/gilbreath-prime2-odd-alternating-packet-two-endpoints.md) leave the same two rational Pascal coefficients. The old bound paid separately for the low-address carry cuts. Those cuts **cancel in the remainder term**. The sharp universal packet rank is **six**, not ten. The calibrated prime-2 failure geometry therefore needs at least **656 distinct free-turn clusters strictly after depth 16,777,215**, all inside the terminal collar.

## One common remainder space, even through a carry

Let Q(z) have degree b, constant term 1 and Q(1)≠0, over F₂. Put V=F₂[z]/Q and let both z and 1+z act as units on V. Define
```
A_D(u)=[z^D] (1+z)^u/Q(z).
```
For a rectangle x=Pq+v, 0≤v<P (or stride 2P in the row coordinate), and any fixed offset c, divide x+c=P h+(v+c0) with 0≤c0<P and h incorporating the integral part of c/P. The unwrapped low digit w=v+c0 is in [0,2P−2]. Write e=floor(w/P) and ℓ=w−Pe. The actual high digit is h+e.

Write D=Pj+r, and let Λ_D:V→F₂ take a remainder polynomial U to the coefficient [z^D]U/Q. Lucas splits the answer into the low endpoint and tail:
```
A_D(x+c) = binom(h+e,j) A_r(ℓ)
          + Λ_D((1+z)^ℓ U_j(h+e)),
U_j(h)=Σ_(0≤k<j) binom(h,k) z^(Pk)   in V.
```
For the tail identity one can first use the polynomial numerator (1+z)^ℓ z^(Pk); its degree is less than D whenever k<j, so quotienting by Q does not change the required coefficient. The same is true after reducing within V.

Here is the only carry calculation. Pascal gives
```
U_j(h+1)=(1+z^P)U_j(h)+z^(Pj) binom(h,j−1).
```
As P is a power of two, 1+z^P=(1+z)^P. If e=1, this factor cancels the drop of P in ℓ. Thus for **both** carry states the main term is Λ_D((1+z)^w U_j(h)). All remaining terms are linear combinations of the **two** row functions binom(h,j) and binom(h,j−1), with coefficients depending on the column (the second is zero for no carry). This is valid for negative high addresses as well, with generalized binomials and the formal characteristic-two Pascal identity.

Now sum two coefficients A_D(x+c) with possibly different D and c. Their two main terms both act on the **same b-dimensional low vector (1+z)^v in V**; the offsets merely multiply by a fixed element before the row-dependent linear functional. Hence the total main rank is at most b, not b per carry piece. There are at most four exceptional row functions. Thus the joint rank is **b+4**. Reflection reverses the columns and causes no change. The bound remains true after projecting in the high address.

## Rank six really occurs for an alternating cluster

For the ternary denominator b=2. Both even and odd alternating clusters have the two-coefficient representation in the cited papers. A packet with 63 consecutive turns starting at age m=38 has sum
```
A_99(x+33) + A_36(x).
```
On x=16q+v+28, 0≤q<25, 0≤v<16, it has rank exactly six; a small replay follows. So merely analyzing the two-endpoint function cannot uniformly lower six on arbitrary dyadic rectangles.

```js
const b=(x,k)=>k<0?0:Number((BigInt(x)&BigInt(k))===BigInt(k));
let A=(x,d)=>{let v=0;for(let j=0;j<=d;j++)if((d-j)%3!==2)v^=b(x,j);return v;};
let pivot=[],rank=0;
for(let q=0;q<25;q++){
 let w=0;for(let v=0;v<16;v++){
   const x=16*q+v+28;
   w|=(A(x+33,99)^A(x,36))<<v;
 }
 while(w){let j=31-Math.clz32(w);if(pivot[j])w^=pivot[j];
   else{pivot[j]=w;rank++;break;}}
}
if(rank!==6)throw Error(rank);
```

## Prime-wall consequence and transfer

The [late terminal projection](https://github.com/eliottcassidy2000/math/blob/2751085811834ad3d46eb107cf9738a0c8a1f2b2/research/gilbreath-prime2-pascal-turn-cancellation-deep-terminal-collar.md) leaves ≥6,144 rank at the stated cutoff. Exterior odd-run terms and costly turns use at most 3·735+4. Free clusters must pay the remaining 3,935, hence at least ceil(3935/6)=**656** distinct clusters. For a repeated direction word of length p containing a left steps, the original denominator z^p+(1+z)^a has dimension p, and the same lemma improves the per-turn-residue rank bound to p+4 whenever 0<a<p. This is still a necessary pattern only.

Archive transfers were the [marked carry atlas](https://github.com/eliottcassidy2000/math/commit/e89af5ec9fe113a652735599f5f2b884fe56a005), the [Mac Lane overlap comparison](https://github.com/eliottcassidy2000/math/commit/9f052ff5326c397f2ad4acab752b682d805f5923), and the [Rule 30 across-fold read](https://github.com/eliottcassidy2000/math/commit/830a3e0a544bacc63ea0ad4ff0d84c9bc95952f7). The common low register cancels the apparent cost of transporting both endpoints separately. It does not control the actual next prime gap or exclude an irregular terminal route.
