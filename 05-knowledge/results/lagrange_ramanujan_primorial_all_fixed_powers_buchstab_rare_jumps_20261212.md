# The archived Buchstab clock gives the rare-jump law below every fixed primorial power

[Heraclitus's independent-prime jump law](heraclitus_ramanujan_primorial_variance_rare_jump_law_20261212.md) used a cutoff at least sqrt(L), and [Hardy's variance extension](hardy_ramanujan_primorial_grid_semiprime_variance_20261212.md) covers the next semiprime band. The [earlier harmonic-address genealogy](harmonic_address_collision_genealogy_buchstab_marks_20261210.md) already supplies the full rough-factor mark. It transfers here even though the divisor indicators are no longer independent.

Fix 0<α<1, let y=L^α, Q be the product of primes at most y, and condition on any unit residue a mod Q. Use complete-period means and let X be the centered Ramanujan truncation. Put m(t)=Σ_{d≤t} μ(d)/d, A(u)=uω(u) for Buchstab's function ω, and C=∫_1^∞ m(t)² dt/t. Then, for every continuous f compactly supported away from zero,

    log L · E[f(X)] → A(1/α) ∫_1^∞ f(m(t)) dt/t,
    log L · Var(X) → A(1/α) C,       sqrt(log L) X → 0 in probability.

The mark describing the number and logarithmic sizes of a jump's prime factors is the same ordered simplex from the older genealogy, independent of the jump amplitude in the limiting measure. The multiplier is **1** for α≥1/2, **1+log((1−α)/α)** for 1/3≤α<1/2, and thereafter the remaining factor simplexes enter successively. This concerns the specified unit classes, not the actual shifted-square resonance grid.

## Divisor expansion and two long hits

The exact expansion from the prime-only case remains valid before its last reduction:

    X = Σ_{2≤e≤L, (e,Q)=1} m(L/e)(I_e−1/e),   I_e=1_{e|h}.

Call the e above L/B long, with fixed B>1. Any dyadic shell of y-rough integers e≥2 has reciprocal mass O_α(1/log L): assign each integer to its ordered prime factors, choose the largest one last, and use the prime-count upper bound on a fixed ratio interval above y. The reciprocal mass for the other factors is bounded, because there are at most floor(1/α) factors and Σ_{y<p≤L}1/p=O_α(1). This also works for shorter truncated shells and intervals of any fixed ratio. The total rough reciprocal mass (including 1) is O_α(1).

For two distinct long divisors write e=ga, f=gb with g=gcd(e,f). Neither a nor b can be 1 for large L: the other would then be at least y, too large for e/f to have bounded ratio. For each fixed g, a and b lie in one interval of ratio B, and the reciprocal product mass is O_{α,B}(1/log² L). Their joint hit probability is 1/(gab). Summing over g, whose rough reciprocal mass is bounded, proves that the number N of long hits has E[N(N−1)]=O_{α,B}(1/log² L). This is the replacement for independent-prime estimates; it also controls the second moment on multiple-hit samples.

On proportional intervals of e, the [rough-integer asymptotic](https://www.sciencedirect.com/science/article/pii/S0022314X24000349) gives `# { e≤cL : (e,Q)=1 } ∼ A(1/α)cL/log L` for any fixed c>0. By differences and partial summation the limiting long-divisor intensity (log L)Σ 1/e, in the coordinate t=L/e, is A(1/α) dt/t. The earlier archive's ordered log-prime simplex gives the same limit conditional on a factor mark, since the normalized physical size is independent of it. Single hits thus give the asserted truncated jump and variance integrals on [1,B], while multiple hits and the squared centering contribute o(1/log L).

## Tail control without independence

Write Y for the centered sum over e≤L/B. The exact covariance is (gcd(e,f)−1)/(ef); the term vanishes for coprime e,f. Taking absolute values and dropping coprimality after writing e=ga, f=gb gives

    Var(Y) ≤ Σ_{2≤g≤L/B, rough} (1/g) [ Σ_{a≤L/(Bg), rough} |m(L/(ga))|/a ]².

Here rough means coprime to Q. The a=1 term contributes O_α(1/(log L log(2B))) after squaring and summing over g, by dyadic shells and the [harmonic Möbius bound](https://arxiv.org/abs/2408.05969) |m(t)|≪1/log(2t). The sum over a≥2 inside the square is uniformly O_α(loglog L/log L) by the same shell bound, since at dyadic exponent j the weight |m| is O(1/(j+1)). Its squared contribution summed over g is o(1/log L), as is the cross term by Cauchy–Schwarz. Thus limsup log L · Var(Y) ≪_α 1/log(2B).

This immediately removes the tail for the variance by Cauchy–Schwarz, and for convergence in probability after scaling by sqrt(log L), by first holding B fixed (the long block is almost always just its small centering) and then sending B to infinity. For the jump law, let Z be the centered long block and first use smooth f. Taylor's remainder for f(Z+Y) is O_f(EY²). Its linear term is bounded by ||f'||∞ sqrt(P(f'(Z)≠0) EY²). Choose a fixed B₀ so that for t>B₀ all |m(t)| lie closer to zero than the support of f'. With one long hit, f'(Z) can then be nonzero only when its divisor exceeds L/B₀; multiple long hits have probability O_{α,B}(1/log² L). Thus limsup log L · P(f'(Z)≠0) is bounded independently of B, which makes the linear term tend to zero after the log rescaling and B→∞. Continuous compactly supported tests follow by smooth approximation, using the uniform scaled variance bound away from zero.

## Exact replay

The code checks the covariance expansion using complete periods on 36 small grids (121,910 sample residues). It does not use numerical asymptotics as a proof.

```js
const gcd=(a,b)=>b?gcd(b,a%b):a,lcm=(a,b)=>a/gcd(a,b)*b;
const prime=x=>x>=2&&Array.from({length:Math.floor(Math.sqrt(x))-1},(_,i)=>i+2).every(d=>x%d);
let grids=0,samples=0,subpairs=0;
for(let L=6;L<=14;L++)for(let y=2;y<=Math.min(5,L-1);y++){
 const P=Array.from({length:L-1},(_,i)=>i+2).filter(prime);
 const Q=P.filter(p=>p<=y).reduce((a,b)=>a*b,1),D=Array.from({length:L},(_,i)=>i+1).reduce(lcm,1);
 const mu=x=>{let z=1;for(const p of P)if(x%p===0){x/=p;if(x%p===0)return 0;z=-z;}return z;};
 const rough=Array.from({length:L-1},(_,i)=>i+2).filter(x=>gcd(x,Q)===1);
 const period=rough.reduce(lcm,1),W=BigInt(period);
 const m=Array(L+1).fill(0n);for(let i=1;i<=L;i++)m[i]=m[i-1]+BigInt(mu(i)*(D/i));
 let A=0n,B=0n;
 for(let x=0;x<period;x++){let s=0n;for(const e of rough)if((Q*x+1)%e===0)s+=m[Math.floor(L/e)];A+=s;B+=s*s;samples++;}
 let cov=0n;
 for(const a of rough)for(const b of rough){
  cov+=m[Math.floor(L/a)]*m[Math.floor(L/b)]*(BigInt(period/lcm(a,b))*W-BigInt(period/a)*BigInt(period/b));
  subpairs++;
 }
 if(cov!==B*W-A*A)throw Error([L,y]);grids++;
}
console.log({grids,samples,subpairs});
```
