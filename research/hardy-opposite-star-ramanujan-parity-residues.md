# The last staircase residue before parity independence is a Ramanujan sum

In [Euler's uniform opposite-star state model](https://github.com/eliottcassidy2000/math/blob/699c59957e2895288eed2741d43612fbb555769d/research/euler-opposite-star-uniform-state-staircase-clock.md), each subset S of {1,…,m} is equally likely. The replacement count is R=|S| and the distance is D=sum S. [Gauss and Kaczynski's dyadic comparison](https://github.com/eliottcassidy2000/math/blob/cc869a1404141e1b94e5db8d5dc834350077b9f8/research/gilbreath-opposite-star-joint-parity-dyadic-cutoff.md) gives a two-residue defect one row before the joint cutoff. Here is the general modulus law. It measures independence from parity, not uniformity of distance.

For b≥2, write A_m(j) for the number of even-R subsets minus odd-R subsets at D≡j mod b. Then:

- R mod 2 is independent of D mod b exactly at m≥b (for m≥1). At odd or mixed modulus, D itself never becomes uniform. Thus independence and uniformity split.
- At m=b−1, A_m(j) is exactly Ramanujan's sum c_b(j). The joint law is at TV distance 2^(ω(b)) φ(b)/2^b from the product of its own marginals, where ω counts distinct primes. Modulo 6 the signed counts are (2,1,−1,−2,−1,1), so all six residues carry a parity defect and the TV distance is 1/8.
- For b≥4 and m=b−2, the signed counts are the unique zero-mean cyclic antiderivative: A_m(j)−A_m(j+1)=c_b(j).
- For m a positive multiple of b and non-dyadic b, let p be the smallest odd prime divisor of b. Distance retains a dominant clock of order p even after the parity mark has become independent. More precisely, b Pr(D≡j)−1 is the sum over odd divisors d>1 of b of c_d(j) 2^(−m(1−1/d)). Each term is an exact harmonic component. The error after the leading prime-order term decays faster exponentially at fixed b.

## Proof

The unnormalized Fourier transforms are P_m(z)=∏_(k=1)^m (1+z^k) for total counts and Q_m(z)=∏_(k=1)^m (1−z^k) for signed counts. At a character of order d, Q vanishes iff m≥d. Parity is fair already at m=1, so Fourier inversion proves the independence criterion. P vanishes iff d is even and m≥d/2. Its nontrivial coefficients can all vanish only for a dyadic modulus, exactly when m≥b/2.

At m=b−1, every nonprimitive character vanishes in Q. At a primitive b-th root, the other b−1 roots run through all nonidentity b-th roots. Their product ∏(1−z^k)=b follows by evaluating (X^b−1)/(X−1) at 1. Inverting gives the sum of primitive characters, i.e. [Ramanujan's c_b](https://ramanujan.sirinudi.org/Volumes/published/ram21.pdf). For b≥4 every proper divisor of b is at most b−2; deleting the last factor therefore only changes primitive coefficients. Multiplying Q_(b−2)(z) by 1−z^(-1) recovers Q_(b−1)(z), proving the difference relation, with the mean zero since m≥1.

For the product of marginals, the two parity cells over each j differ from independence by ±A_m(j)/2^(m+1). Thus TV is sum_j |A_m(j)|/2^(m+1). At prime power p^e, c_(p^e) is φ(p^e) at 0, −p^(e−1) at the other p−1 multiples of p^(e−1), and zero elsewhere, by subtracting the imprimitive character sum. The absolute mass is 2φ(p^e), and CRT multiplies it across primes. The dyadic formula b/2^b follows.

For the final bullet, a full period of P at an odd-order root d has product 2, by evaluating X^d−1 at −1. At even order the product is zero. Each odd d contributes exactly its primitive character sum after inversion. This signed expansion is an analogue of the [Ehrhart degree law's signed correction](https://github.com/eliottcassidy2000/math/blob/3d796f6ae0245ceaa5cbf2684b810538a7a1ede4/research/gilbreath-swap-ledger-ehrhart-eulerian-total-variation.md), but in a cyclic group with exact damping rates. It concerns uniform states of the named interval, not uniform shortest paths, actual prime gaps, or Gilbreath's conjecture.

## Integer replay

Checks all four modular cutoff and signed-count assertions on 3,476 pairs (b,m); no evaluations of complex roots.

```js
const ok=(x)=>{if(!x)throw Error("check")};
function table(b,m){
  let U=Array(b).fill(0n), A=U.slice();U[0]=A[0]=1n;
  for(let j=1;j<=m;j++){
    const V=U.slice(), B=A.slice();
    for(let x=0;x<b;x++){V[(x+j)%b]+=U[x];B[(x+j)%b]-=A[x];}
    U=V;A=B;
  }
  return [U,A];
}
function mu(n){let s=1;for(let p=2;p<=n;p++){if(n%p)continue;n/=p;s=-s;if(n%p===0)return 0;}return s}
function c(b,j){let s=0;for(let d=1;d<=b;d++)if(!(b%d||j%d))s+=d*mu(b/d);return BigInt(s)}
let cases=0;
for(let b=2;b<=80;b++){
  for(let m=1;m<=b+3;m++){
    const [U,A]=table(b,m);
    ok(A.every(a=>a===0n)===(m>=b));
    ok(U.every(u=>u===U[0])===((b&(b-1))===0&&2*m>=b));
    if(m===b-1)ok(A.every((a,j)=>a===c(b,j)));
    if(m===b-2&&b>=4)ok(A.every((a,j)=>a-A[(j+1)%b]===c(b,j)));
    cases++;
  }
}
console.log(cases);
```
