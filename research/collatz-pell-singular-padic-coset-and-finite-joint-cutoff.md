# Exact singular Pell-row lifts and a finite cutoff for a joint prime bank

The [zero-aware width-86 lift](https://github.com/eliottcassidy2000/math/blob/06b0a2fac20db1af406025f12946db7a073edf4b/research/collatz-width86-pell-zero-aware-skip-and-padic-lift.md) proves simple zeros lift when the generator order grows immediately and the phase constraint is prime to p. The [joint CRT peeling](https://github.com/eliottcassidy2000/math/blob/fb8a2ba99928a18dbb35088f6b952b55e52c1880/research/collatz-pell-square-clock-global-crt-row-peeling.md) preserves feasibility at the mod-p clock level. Here is an exact all-precision test for a **fixed retained phase** at a finite bank, including singular zeros and phase constraints divisible by the lifting prime.

## The reachable coordinate is an exact p-adic ball

For p≥7 let `u+v√6=(1+√6) ε^e` with ε=5+2√6, so the norm is −5. Fix a class e=e₀+Lt, where L is a positive multiple of the order of ε modulo p. Let s be the p-adic valuation of ε^L−1 in the unramified quadratic étale ring (the minimum valuation of its two coefficients). This is finite, and its first nonzero term is `p^s d√6` with d a unit, because ε^L has norm one. Successive pth powers move that first term from depth s to s+j with the same leading coefficient. Thus u or v, whichever has a unit companion, ranges over exactly the ball z₀+p^s Z_p as t ranges over Z_p. At least one choice is available since u²−6v²=−5. Each next t digit adds a nonzero multiple of p^(s+j) to the chosen coordinate (the multiplier is d u for v, and 6d v for u). This is a bijection digit by digit, not just an inclusion or a claim that p∤L.

If v is chosen, the row is F=A z²+B with A=α, B=β. If u is chosen use A=α/6, B=β+5α/6. Coefficients are assumed p-adically integral. The constant-row case A=0 is an ordinary square test.

## Exact decision on the ball

**Ball not centered at zero:** if t₀=v_p(z₀)<s, then z² ranges over z₀²+p^(s+t₀) Z_p. Divide by p^(2t₀) and use the unit derivative of squaring on the resulting unit ball. Hence the F-values form the ball with center γ=A z₀²+B and depth D=s+t₀+v_p(A). It contains a square iff γ≡0 mod p^D or the valuation of γ is even and its leading unit is square modulo p. Precision D decides it.

**Ball centered at zero:** set Δ=A p^(2s). The test is whether B+Δz² can be a square for some z∈Z_p. If B=0 the answer is yes. Otherwise put b=v_p(B), d=v_p(Δ), and write B₀,Δ₀ for their units.
1. If B is itself a square, say yes.
2. If d<b and Δ is itself a square, say yes.
3. Otherwise, if b≥d and b−d is even, then for b even say yes; for b odd say yes exactly when −B₀/Δ₀ is a square modulo p.
4. In all other cases say no.

In cases with unequal valuations one of the summands controls the leading unit, so the only remaining possibility is equality of valuations, realizable at z=p^((b−d)/2) times a unit. If b is odd, the normalized leading term must cancel; the cancellation equation has unit derivative and lifts to an exact zero if and only if its residual unit ratio is square. If b is even, the residual equation W²−Δ₀ Z²=B₀ is solvable: this is split multiplication when Δ₀ is square and the surjective finite-field norm when it is nonsquare. Since B₀≠0 at least one variable is nonzero, so one partial derivative lifts. In the branch not handled by item 1, the residual Z cannot be zero. These arguments show that **precision b+1 suffices in the centered case** even if the first residue root is singular. They also cover late order growth, through s rather than an immediate-growth assumption.

## Joint statement for finitely many rows

Let L be the lcm of the mod-p orders of ε at the primes in the bank and the externally imposed modulus M. For one admissible e₀ mod L, perform the ball test separately at each p, computing the local s using this **same** L. Then these local tests all pass **iff** for every finite vector of requested prime-power precisions there exists one common integer exponent e≡e₀ mod L satisfying them all.

Indeed each local witness gives a p-adic t; use its required initial digits in e=e₀+Lt. These requests on t have pairwise coprime moduli across primes, so CRT gives a shared integer t. Conversely, if all finite precisions pass then each row has a p-adic witness by compactness (use the closed nested sets of t and square roots). If e₀ is not specified, the finite residue classes modulo L can be tested as a union. Thus the coupling is entirely in selecting e₀ and retaining the p-adic depth of the common L; once selected, extra precision digits no longer introduce a new cross-prime coupling. This does not find a retained width-86 tape, or imply that the lifted p-adic exponents come from one integer making actual squares over Z.

## Small-prime exhaustive check of the centered branch

```js
const val=(n,p)=>{let t=0;while(n%p===0){n/=p;t++;}return [t,n];};
for(const p of [3,5,7,11]){
 const square=Array.from({length:p},(_,x)=>x*x%p);
 const mod=(x,m)=>(x%m+m)%m;
 const is=(x)=>square.includes(mod(x,p));
 for(let b=0;b<3;b++)for(let d=0;d<5;d++)for(let B=1;B<p;B++)for(let D=1;D<p;D++){
  const yes=(b%2===0&&is(B))||(d<b&&d%2===0&&is(D))||
    (b>=d&&(b-d)%2===0&&(b%2===0||is(-B*Array.from({length:p},(_,x)=>x).find(x=>x*D%p===1))));
  const m=p**(b+1),S=new Set(Array.from({length:m},(_,x)=>x*x%m));
  let observed=false;for(let z=0;z<m&&!observed;z++)if(S.has((B*p**b+D*p**d*z*z)%m))observed=true;
  if(yes!==observed)throw Error([p,b,d,B,D,yes,observed]);
 }
}

```
