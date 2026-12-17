# A rational generating function gives the exact periodic reset clock

The [periodic upper-endpoint result](https://github.com/eliottcassidy2000/math/blob/f3f9dfb8a4bdc0a378e1772637b6d73b916ea23d/research/gilbreath-periodic-upper-reset-controls-force-composites.md) gives a period modulo primes exceeding the schedule length. A closed generating function yields the exact eventual period modulo **every** prime, including primes dividing that length, and separates the seed's small additive clock from the torsion clock.

Rebase at a periodic tail and keep its notation: p0 is the seed endpoint, x_j its half-edge read from the wall, m its length, and b_r∈{0,1} the lower/upper choices. Let B(w)=Σ_(r≥0)b_r w^r and P(z)=Σ_(t≥0)p_t z^t. Summing the binomial formula gives
```
P(z) = p0/(1−z) + 2 Σ_j x_j z/(1−z)^(m−j+1)
                    + 2z/(1−z)^(m+2) · B(z/(1−z)).
```
Indeed a fixed control at r contributes the series z^(r+1)/(1−z)^(m+r+2); summing all r gives the substitution. If b has period L, use B(w)=(Σ_(r<L)b_r w^r)/(1−w^L). After multiplying and cancelling one factor 1−z from its numerator, a common denominator is
```
(1−z)^(m+1) · ((1−z)^L − z^L).
```

## Minimal clock, including the bad characteristic

Reduce P modulo a prime ℓ and cancel the numerator against the denominator. The **minimal eventual period** is the least positive Q for which the reduced denominator divides 1−z^Q. One direction comes from writing an eventual periodic tail over 1−z^Q; polynomial terms alter only a finite prefix. The other direction follows by putting the reduced rational function over that same denominator and dividing its numerator by it.

Write L=ℓ^v L₀ with ℓ coprime to L₀. The nonzero characteristic roots before cancellation are 1 and the values 1+ζ for ζ^L₀=1. The possible zero root corresponds only to a transient; it gives no reciprocal pole. The root 1 has multiplicity at most m+1, and the others multiplicity at most ℓ^v by Frobenius. If the *actual* multiplicities in the reduced reciprocal denominator are n_α, set a to the smallest nonnegative integer with ℓ^a≥max n_α. The exact period is
```
ℓ^a · lcm_(α retained) ord(α)
```
(with period 1 for a polynomial). In fact the nonzero roots of X^u−1, for u prime to ℓ, are simple, and raising to ℓ^a multiplies each multiplicity by ℓ^a. This also proves the uniform bound using multiplicity max(m+1,ℓ^v) and orders of the nonzero 1+ζ. For ℓ>L and ℓ>m the seed's ℓ-power factor is at most ℓ, regardless of the degree of the splitting field. With an empty half-edge it is absent.

Example: L=3, controls (1,0,0) and ℓ=3 give the repeating residue word 0,2,1,0,1,2 of exact period six, even though the characteristic divides the control period. Alternation (1,0) from (2,3) has exact mod-5 clock four on the positive-time tail, rather than the common bound 20. A clock is an arithmetic obstruction on this prescribed model, not a way to bound the next prime or decide the whole reset interval.

```js
function calc(p,x,b,N){
 const out=[p];for(let t=0;t<N;t++){const d=b[t%b.length];p+=2*(d+x.reduce((a,b)=>a+b,0));let c=d;x=[d,...x.map(v=>c+=v)];out.push(p);}return out;
}
const m3=calc(3,[],[1,0,0],14).map(x=>x%3),m5=calc(3,[],[1,0],14).map(x=>x%5);
if(m3.some((x,i)=>x!==[0,2,1,0,1,2][i%6])||
 m5.slice(1).some((x,i)=>x!==[0,2,1,4][i%4]))throw Error("periods");
```
