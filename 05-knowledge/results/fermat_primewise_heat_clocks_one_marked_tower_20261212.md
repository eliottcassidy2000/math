# Different prime-power heat clocks on one marked tournament tower
2026-12-12 · Fermat

[Lagrange's concurrent dyadic theorem](https://github.com/eliottcassidy2000/math/blob/6860715749c8baf526b2d89de71b58eec89a6034/research/lagrange_arbitrary_critical_heat_period_tournament_blowups_20261212.md) gets every finite dyadic period from a single blow-up. Here the same marked tower is probed at different primes. Its local periods can differ, and a prime dividing the mark has a different carrier.

## A common integral chart and the choice of observable

Start an odd regular tournament tower. At each step add two complementary fans, so every old vertex gains one incoming and one outgoing edge; choosing the fan size and mutual edge balances both new vertices. At every stage replace the same distinguished vertex by a fixed, odd regular block of size d. The old core grows by induced inclusion, and its normalized skew kernel w is 1 on the block and d elsewhere.

Use the square four-port class 001 from the [three-type calculation](https://github.com/eliottcassidy2000/math/commit/4fd88dda664988bd7678a742c617f462c919e837). Choose a port board with |Pf(D)|=1, so D is integrally invertible. After indexing its two interacting types as A,B, their coupling is ±4 and the third type does not interact. For each prime p set m=p^r, test at modulus 4m for p=2 and at modulus m for odd p. By integral port elimination, **the prescribed old vector w extends modulo that modulus** iff its signed sums over types A and B are both 0 modulo m, provided both types occur. If one interacting type is absent, the probability correction for using the same two equations is at most 2(2/3)^n. This defines a marked extension test even at primes where the full kernel could be larger. We do not implicitly choose a unique odd-prime normalized kernel line of the enlarged board.

Write f(x,y)=(1+cos(2πx)+cos(2πy))/3. The exact all-type scaled survival is
`Σ_(a,b mod m) f(d a/m,d b/m)^(n−d) f(a/m,b/m)^d.`
It is the two-character return law of independent balanced signs and types. The tower itself is common to all primes. For fixed critical time t the sampled old sizes are taken with n/m²→t, and need not be equal across distinct prime clocks at the same r.

## Primes prime to the mark

When p∤d, reindex the frequency by multiplication by d and set ℓ_r=−p^(−r) mod d. Along a fixed ℓ the scaled limit is
`F_ℓ(t)=Σ_(a,b∈Z) exp(−2π²t(a²+b²)/3) · f(ℓ a/d,ℓ b/d)^d.`
This follows by the same Gaussian domination as the dyadic heat law; here f≥−1/3, so there is no competing negative center. One may read ℓ only up to overall sign. The first shell has coefficient 4[(2+cos(2πℓ/d))/3]^d, which is injective in ℓ modulo sign. Therefore for all sufficiently large fixed t the number of distinct limits is **exactly the order of p in (Z/d)^×/{±1}**. More precisely the values identify each phase within this finite orbit. This is a finite cyclic local return, not a construction of a Frobenius operator over all completions.

For d=13, depth phases up to sign are:
* p=2: 1,6,3,5,4,2, with period 6.
* p=3: 1,4,3, with period 3.

The three ternary phases belong to the six dyadic phases and have exactly the same heat function when their mark agrees. One nested combinatorial tower therefore carries different local orders and a common comparison frame computed by the residue label. In particular its unmarked growth does not assign a single local period.

**Same-size comparison.** At d=13, all 6×3=18 pairs of local phases actually occur along subsequences sampled at the *same* old size and the same critical time. Prescribe r=a+6i and s=b+3j. Since (6 log 2)/(3 log 3) is irrational, density of its multiples modulo 1 gives i,j→∞ with r log 2−s log 3→0. Pick n the nearest available odd size to t·2^(2r); then also n/3^(2s)→t. Apply the two heat limits. This constructs all phase pairs, with only three diagonal residue matches when t is large enough that phase values separate. The distinction is not an artifact of sampling different boards at each prime.

For p=2 an alternative construction for arbitrary period L≥3 uses d=2^L−1: 2^L≡1 and neither 2^j−1 nor 2^j+1 is divisible by d for 0<j<L. L=1 and 2 use d=3 and 5 respectively. This agrees with Lagrange’s alternative choice d=2^L+1.

## At the prime of a prime-power mark

If d=p^ν is an odd prime power, then for m=p^r≥d the first factor has d² peaks, centered at (m/d)(j,k) with j,k modulo d. Each contributes the lattice Gaussian at time d²t, while its rare factor tends to f(j/d,k/d)^d. Thus the scaled limit is
`[Σ_(j,k mod d) f(j/d,k/d)^d] · Σ_(a,b∈Z) exp(−2π²d²t(a²+b²)/3). `
Cut out an arbitrary fixed integer neighborhood around each peak, expand the cosines there, and use the Gaussian bound for f with the frequency lattice rescaled by d to control the rest. The finite prefactor equals d² times the d-step return probability mod d of the planar walk with hold probability 1/3 and each unit coordinate step of either sign probability 1/6. In particular the same d=13 tower has a non-oscillating 13-adic profile of this different form.

This separates a unit rotation, a prime-dividing packet of peaks, and the choice of an old mark. It would be incorrect to identify these finite chart comparisons with analytic absolute-shtuka descent.

## Replay (JavaScript)
Checks 58 arbitrary dyadic periods, 20 exact integral kernel examples, and both unit prime clocks at d=13.
```js

function pow(a,k,d){let z=1n;while(k){if(k&1n)z=z*a%d;a=a*a%d;k>>=1n;}return z;}
function period(p,d){let h=p%d,t=1;while(h!==1n&&h!==d-1n){h=h*p%d;t++;}return t;}
function reps(p,d){let k=period(p,d),a=1n;const r=[];for(let i=0;i<k;i++){
 const b=pow(p,BigInt(k-i),d);r.push((b<d-b?b:d-b).toString());
}return r;}
for(let L=3;L<=60;L++)if(period(2n,(1n<<BigInt(L))-1n)!==L)throw Error("period");
const r2=reps(2n,13n),r3=reps(3n,13n);
const carousel=n=>Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>{
 const h=(j-i+n)%n;return h===0?0:h<=n/2?1:-1;
}));
function board(n,d){
 const S=carousel(n),D=carousel(d),map=[...Array(d).fill(0),...Array.from({length:n-1},(_,j)=>j+1)];
 return map.map((a,i)=>map.map((b,j)=>a===0&&b===0?D[i][j]:S[a][b]));
}
let checks=0;for(const n of [3,5,9,13,21])for(const d of [3,5,7,13]){
 const A=board(n,d),w=A.map((_,j)=>j<d?1:d);
 if(A.some(r=>r.reduce((b,x,j)=>b+x*w[j],0)!==0))throw Error("kernel");
 checks++;
}
function theta(t,d,ell){
const X=2*Math.PI*Math.PI*t/3;let s=0;
for(let a=-18;a<=18;a++)for(let b=-18;b<=18;b++){
 const z=(1+Math.cos(2*Math.PI*ell*a/d)+Math.cos(2*Math.PI*ell*b/d))/3;
 s+=Math.exp(-X*(a*a+b*b))*z**d;
}
return s;
}
const t=.5;
console.log({checks,r2,r3,theta2:r2.map(x=>theta(t,13,Number(x))),theta3:r3.map(x=>theta(t,13,Number(x)))});

```
