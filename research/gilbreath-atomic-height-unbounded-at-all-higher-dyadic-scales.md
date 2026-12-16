# The three-mark Gilbreath height failure is unbounded at every higher dyadic scale

At scale s the physical marks in the [atomic strip circuit](https://github.com/eliottcassidy2000/math/blob/6d4be7a6a344a1abd15d3deb73e750c0b3dd2386/research/gilbreath-atomic-four-strip-exact-width-rank.md) are a_0, a_(3s), (D^s a)_s and (D^(3s) a)_0, with D adjacent absolute differences. The [scale-one height certificate and the prime-331 counterexample](https://github.com/eliottcassidy2000/math/blob/113ce6c6d96972f9b406377eeb17a27e8fae9439/research/fermat-gilbreath-atomic-signed-wheel-height-and-dyadic-failure.md) separate the first two scales. At every dyadic s≥2 there is in fact **no finite height bound from the three fixed marks and passage of all prime wheels**. The two endpoints can be held fixed while the fourth mark tends to infinity.

## Exact nonlinear block dilation

Let B_L repeat each entry of a row exactly L times. For all rows a, finite and with ordinary shrinking ends,

    D^L B_L(a) = B_L(Da)    iff    L is a power of two.

After one difference, the only potentially nonzero entries are at block boundaries, spaced L apart, with amplitudes from Da. Each length-L dependency window for the remaining L−1 differences meets exactly one boundary. With one nonzero input A≥0, the whole cone consists of 0 and A, and absolute differences reproduce XOR exactly. Its terminal entries across the L output windows belonging to one boundary therefore equal A times the L binomial coefficients in row L−1 mod 2, in some order. All coefficients are odd iff L is a power of two: over F2, (1+x)^n factors as the product of (1+x^(2^j)) over the set bits of n. For necessity choose the two-entry row (0,1); a missing coefficient leaves a hole. Iteration at a power of two gives D^(jL)B_L(a)=B_L(D^j a). This gives an exact integer dilation on block-repeated inputs, not a claim that every integer word obeys mod-2 dynamics.

## A fixed-mark ray, admissible at all primes

Take the seven-entry template v=(0,0,5,0,5,1,0). The two middle comparisons both have magnitude 5, so (D²v)_2=0. Direct difference rows are

    (0,5,5,5,4,1)
    (5,0,0,1,3)
    (5,0,1,2)
    (5,1,1)
    (4,0)
    (4).

Fix s=2L with L dyadic. Start from B_L(v) and retain its first 6L+1 entries; this truncation preserves every named dependency window. For any A,T>0 take the half-gap row a=A+T B_L(v), with the same truncation. Translation invariance after the first difference and positive homogeneity give the exact four reports (A,A,0,4T). The largest input is A+5T. In particular the failure is not an isolated small carry.

Let P be the product of all primes at most 6L+2. Fix A=P and let T range over positive multiples of P. Every offset obtained by summing the doubled half-gaps is divisible by each prime up to 6L+2, so it misses all nonzero residues there. Any larger prime is automatically admissible because there are only 6L+2 points. Hence no collection of prime wheels can give a finite bound in terms of these fixed three marks at this scale. For each fixed T, [the CRT and Dickson argument for omitted offsets](https://github.com/eliottcassidy2000/math/blob/06424be0aab4801769995ef654e8559882c96749/research/gilbreath-alternating-unit-band-sharp-primorial-and-dickson.md) would realize the whole row on consecutive primes: assign a separate prime larger than the diameter to each omitted offset, preserve admissibility of the desired forms, then apply Dickson. The unrestricted wheel obstruction is unconditional; arbitrarily large failures on actual consecutive primes in this fixed-mark construction are conditional. Neither statement refutes Gilbreath’s leading-one conjecture.

## Replay

```javascript
const diff=a=>a.slice(1).map((v,i)=>Math.abs(v-a[i]));
function fold(a,k){while(k--)a=diff(a);return a;}
const dup=(a,l)=>a.flatMap(x=>Array(l).fill(x));
for(let l=1;l<=64;l++){
  const actual=fold(dup([0,1],l),l).every(x=>x===1);
  if(actual!==((l&(l-1))===0))throw Error(l);
}
for(const l of [1,2,4,8,16,32,64])for(const t of [1,5,18,250]){
  const a=dup([0,0,5,0,5,1,0],l).slice(0,6*l+1).map(x=>123+t*x);
  if(a[0]!==123||a[6*l]!==123||fold(a,2*l)[2*l]!==0||fold(a,6*l)[0]!==4*t)throw Error([l,t]);
}
```
