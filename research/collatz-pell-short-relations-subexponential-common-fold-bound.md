# A common Pell reflection forces a subexponential radical

This sharpens the [cyclotomic prime-power relay](https://github.com/eliottcassidy2000/math/blob/a11301594df2520659abc7874c2d43d866a28fa5/research/collatz-pell-universal-two-prime-power-unshifted-relay.md) and the [square-root divisor bound](https://github.com/eliottcassidy2000/math/blob/c5eedcdb076eea9573517efcdca194d8fcd2a0e0/research/collatz-pell-square-root-fold-bound-and-conditional-prime-relays.md). The stronger bound is **exp(O(√q))**, whereas √S grows exponentially in q. The proof takes a short integer multiple of the alleged common reflection, not just a smaller representative of that reflection.

Let U=5+2√6, V=7+2√6, m=(q−1)/2, U^m=A+D√6 and S=A+3D. Consider an odd prime q of the relay construction, so the prime factors of S are good and their raw reads are on the q exponent phases. For a positive divisor M of S, use the full prime powers in M as separate reads. If they are all folded with the same center c mod q, then at each selected prime power
```
U^c = ±(7−2√6)/5,   so   V U^c = ±5 .
```
The sign may vary between prime powers.

## Pigeonhole a short relation in two coordinates

Choose any integer K≥1. Sort the K+1 residues 0,c,2c,…,Kc mod q into K intervals of length q/K. Two lie in the same interval. Taking their difference produces integers j,r with 1≤j≤K, |r|<q/K and r≡jc mod q. Since U^q=1 modulo S, each prime power in M divides the √6 coefficient of **V^j U^r**. This coefficient is a nonzero integer. Otherwise the element would be rational, of norm 25^j, so (V/5)^j would equal ±U^(−r), an algebraic integer. A positive power being integral implies the base is integral, but V/5 has trace 14/5 and is not an algebraic integer.

The two embeddings of V^j U^r are both positive and each is at most V^K U^(q/K). Their difference divided by 2√6 is the coefficient. Hence every common-center divisor satisfies
```
M < H(q,K) := V^K U^(q/K)/(2√6).
```
Taking K=ceil(√q) gives an explicit subexponential bound; one may instead choose an integer nearest √(q log U / log V).

## Multiplicity and precision consequences

If rad(S) exceeds H(q,K), ordinary primes alone suffice: either one is unfolded, or two have different centers. This uses the original seed and needs no coordinate sign. The same argument works unconditionally for any depth bank whose retained product exceeds H.

For every relay q≥37643, one can retain just **floor(a/46)+1** digits at each p with a=v_p(S), rather than the original full multiplicity a. Indeed the truncated product has log strictly larger than log(S)/46, and log(S)/46 exceeds log H for K=ceil(√q) in this range. For the inequality, use S>U^m/2 and put x=√q. Then log H≤(log U+log V)x+log(V/(2√6)); the quadratic lower bound for log S divided by this linear bound increases for x≥194. At q=37643, the elementary bounds log U>2.29, log 2<0.70, log U+log V<4.77, log(V/(2√6))<0.89 and √q<195 give the claimed strict comparison.

In particular failure for residue-field reads among the factors of S would force some p|S to have **v_p(S)≥47** at q≥37643, and more generally a maximum multiplicity greater than (0.2403−o(1))√q. This follows from log S≤(max v_p(S))·log rad(S). At each such p the multiplicity is also the order of vanishing of U^(p−χ)−1, where χ=(6/p): the cyclotomic identity has unit factors outside S and the exponent multiplier (p−χ)/q is prime to p. Merely finding a repeated prime does not come close to this obstruction.

For the conditional comparison, T=A+2D gives 1+2S²=3T² and gcd(S,T)=1. Ordinary integer abc would give rad(S)≫_ε T^((1−ε)/(1+ε)) for any fixed 0<ε<1, using rad(T)≤T. This exceeds H eventually. That last step is conditional; the divisor ceiling and precision bound are unconditional. The result concerns the relay family, not Collatz descent.

## Replay (JavaScript: exact short reductions, 1,002 phases)

```js
const OUT=console.log;
const mul=(a,b)=>[a[0]*b[0]+6n*a[1]*b[1],a[0]*b[1]+a[1]*b[0]];
const U=[5n,2n], V=[7n,2n];
const conj=z=>[z[0],-z[1]];
function pw(a,n){if(n<0)return pw(conj(a),-n);let b=[1n,0n];for(;n;n>>=1n,a=mul(a,a))if(n&1n)b=mul(b,a);return b;}
function rem(x,m){return (x%m+m)%m;}
function small(q,c,K){
 const seen=new Map;
 for(let i=0n;i<=K;i++){const v=rem(i*c,q),j=v*K/q;
  if(seen.has(j)){const [a,b]=seen.get(j);return [i-a,v-b];}
  seen.set(j,[i,v]);
 }
 throw Error("bins");
}
let checked=0;
for(const q of [7n,11n,19n,37n,53n,101n,251n,523n]){
 const K=BigInt(Math.ceil(Math.sqrt(Number(q)))),[A,D]=pw(U,(q-1n)/2n),S=A+3n*D,T=A+2n*D;
 if(3n*T*T-2n*S*S!==1n)throw Error('abc form');
 for(let c=0n;c<q;c++){
  const [j,r]=small(q,c,K);
  if(j<1n||j>K||r*K<=-q||r*K>=q||rem(j*c-r,q)!==0n)throw Error('short relation');
  if(mul(pw(V,j),pw(U,r))[1]===0n)throw Error('nonzero');
  checked++;
 }
}
if(checked!==1002)throw Error('coverage');
OUT(checked+" exact short relations");
```
