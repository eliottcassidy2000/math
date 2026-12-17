# Signed square chords: an odd-prime exclusion and a separate dyadic exclusion

Use T_s(n)=n/2 when even and (3n+s)/2 when odd, s=±1. This combines the [exact forward prime-power gate](https://github.com/eliottcassidy2000/math/blob/2b255528ea496b07a3aca550decedcfbcbce2a13/research/collatz-cooling-square-chord-exact-prime-power-gate.md), the [signed adjacent bank](https://github.com/eliottcassidy2000/math/blob/4a72fb4cee08f3b7640e84362efbd29765feef52/research/collatz-minus-adjacent-bank-all-dyadic-square-pair-pell-lifts.md), and the [depth-64 step-five chord](https://github.com/eliottcassidy2000/math/blob/c44d62d6861101b7b82433ade2a8c22fdaba045b/research/collatz-depth64-earliest-chord-five-all-classes-square-rival-exclusion.md). A raw chord is n+T_s^t(n). No shorter rival, eventual drop, or Collatz theorem is asserted.

## 1. The odd-prime sign test before locking a dyadic class

For a parity word of length t with k ones, put T_s^t(n)=(3^k n+s C)/2^t and D=2^t+3^k. The affine constant C is computed starting at zero, sending C to 3C+2^j at odd step j (j starts at zero), and leaving it at an even step. A square raw chord on some lift is equivalent to
```
q² ≡ s C 2^(−t)  (mod D).
```
Necessity is immediate; for sufficiency, choose arbitrarily large roots q in one modular progression and set n=(2^t q²−s C)/D. The computed integer n satisfies 3^k n+s C≡0 mod 2^t. That congruence is the unique standard parity cylinder of this word (each step lifts its cylinder by one binary digit). Hence these are actual orbits.

In particular, if k is odd, t≥2, and gcd(C,D)=1, the two signs cannot both work. D≡3 mod 4, so some prime ℓ≡3 mod 4 divides D, and the two unit targets there differ by −1. Without the coprimality hypothesis the exact marked version is this: at ℓ^a exactly dividing D, if b=v_ℓ(C)≥a both pass at that factor; if b<a is odd both fail; if b<a is even, compare the unit s(C/ℓ^b)2^(−t) in the residue field. The sign distinction is active only at an unabsorbed ℓ≡3 mod4. The test is prime-power local, not a Jacobi sufficiency claim.

After k initial odds and r halvings we may write n=2^k u−s, y=(3^k u−s)/2^r. Then D=2^(k+r)+3^k and the signed targets are −s(2^r+1)2^(−r). For **every odd k and even r≥2**, D≡3 mod4, while every prime divisor of 2^r+1 is 1 mod4 because −1 is a square there. Hence one sign is ruled out at a prime before any reverse search, even when the aggregate Jacobi symbol is zero. Nor is the favored sign constant: the minus rail at (7,2) has 129+547=26², while the plus rail at (11,6) has 255301631+345046373=24502². Both land terminal odd and before their first drop. Both signs fail at (5,2): 53 divides D=371 and ±5 are both nonsquares modulo 53.

If r is odd, simultaneous success at odd k would require at least one *absorbed* prime ℓ≡19 mod24: take an ℓ≡3 mod4 dividing D. It must divide 2^r+1 by the local sign test. It is not 3 since 3∤D. The order of 2 has exactly one factor 2, so (2/ℓ)=−1; also (3/2)^k=1 because 2^r=−1 mod ℓ, so (3/ℓ)=(2/ℓ)=−1. The two supplementary residue rules give ℓ≡19 mod24. This is a necessary condition, not an existence statement.

## 2. On paired dyadic classes, the obstruction can live entirely at two

Take depth-B signed classes x_+≡−x_- mod2^B at the same word of length t<B. Reflection is exact on signed integers, and the word sends seed changes divisible by 2^B to landing changes divisible by 2^(B−t). Thus the two chord residues are negatives mod 2^M, M=B−t. Both a and −a are squares mod 2^M **iff** a=0, or M is odd and a=2^(M−1). Indeed if a is nonzero, its valuation is the even valuation of a prospective square. If at least two unit bits remain, one of the opposite units fails mod4. With only one bit left, a=−a and the valuation is even exactly when M is odd. This is a local paired-address rule even if the two actual positive lifts are independently chosen.

In particular, all 74,130 plus depth-64 no-111 survivors admit a raw chord at step five by the cited result. Their reflected minus classes admit **none** there, independently of inverse length. The common plus prefix starts from n≡507 mod512; 507→761→1142→571→857→1286 makes the chord 1 mod8. The reflected class gives 7 mod8, although the odd modulus D=113 is 1 mod4 and cannot distinguish the signs by negating its square status. The existence questions at other steps remain separate.

## Replay of the new signed fixtures

```js
const T=(n,s)=>n%2?(3*n+s)/2:n/2;
for(const [k,r,s,n,y,q] of [[7,2,-1,129,547,26],[11,6,1,255301631,345046373,24502]]){
 let x=n;
 for(let j=0;j<k+r;j++){
  if((x%2===1)!==(j<k))throw Error("word");
  x=T(x,s);if(x<n)throw Error("drop before chord");
 }
 if(x!==y||x%2!==1||n+x!==q*q)throw Error("chord");
}
for(let M=1;M<=12;M++){
 const N=2**M,Q=new Set(Array.from({length:N},(_,i)=>i*i%N));
 for(let a=0;a<N;a++) if((Q.has(a)&&Q.has((N-a)%N))!==(a===0||(M%2===1&&a===N/2)))throw Error("dyadic");
}
for(const [n,s,w] of [[507,1,1],[5,-1,7]]){
 let x=n;for(let t=0;t<5;t++)x=T(x,s);
 if((n+x)%8!==w)throw Error("reflected chord");
}
```
