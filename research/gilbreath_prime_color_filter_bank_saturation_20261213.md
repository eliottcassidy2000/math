# Exactly when a bank of prime-color filters detects both long runs

Cauchy's [terminal phase classification](https://github.com/eliottcassidy2000/math/commit/c2f812dc780a14b90ae67a87937cd343255e49d7) handles one unshifted phase mask. The [aligned full-block calculation](https://github.com/eliottcassidy2000/math/commit/150d9d15e24602883a883e05f39238290d7d0a10) exhibits a different protected read. The common rule is to **cancel the shared difference factors before testing whether the read sees a constant input**. For banked reads, take combinations before canceling.

## The exact bank test

Let a binary color tape have arbitrarily long constant runs of both colors. Split it into P interleaved lanes u_r(n)=c(Pn+r), P arbitrary. Let S advance the lane time, q=1+S, and A(S) be any polynomial matrix over F₂ whose rows give a bank of finite shift-and-XOR reads. Set K=F₂(S), R=F₂[S] localized at q (denominators are nonzero at S=1), and let W be the intersection of the K-row space of A with R^P. Write W_1 for its image under evaluation at 1. Then these are exact alternatives:

- If some w in W_1 has odd coordinate weight, every such color tape gives a non-eventually-periodic bank output (at least one coordinate). An explicit polynomial combination of the outputs is itself always non-eventually-periodic.
- Otherwise there is a single color tape with arbitrarily long runs of both colors on which **all** the reads are identically zero.

**Detection.** Represent an odd residue by a row h in W. Clear denominators in its entries and in its expression as a combination of A's rows. Separate the clearing factor into a power of q and a factor that is nonzero at 1. This yields a polynomial row b with b(1)=h(1) and q^k b in the polynomial row module of A. The sequence b(S)u has arbitrarily long runs of both colors: away from the ends of sufficiently long color blocks, all shifted lanes equal that color, and the sum of the coefficients of b is odd. Thus it is not eventually periodic. Neither is q(S)^k b(S)u. In fact for any nonzero polynomial F, if F(S)z is eventually periodic then z is eventually periodic: solve forward for the last bit from a finite memory and the phase of the eventually periodic forcing. This proves the assertion about a polynomial combination.

**Blindness.** W is a saturated submodule of the free R-module R^P: if a nonzero multiple of an R-vector belongs to W then the vector belongs to the same K-row space. Over the discrete valuation ring R, this implies that W is a direct summand, by Smith reduction. Take a basis of W and extend it to a basis of R^P. Apply this invertible row matrix to the all-ones column. The coordinates paired with the W-basis are zero modulo q by hypothesis. Set those coordinates to zero exactly, leave the other coordinates unchanged, and invert the basis transformation. The resulting rational column v is annihilated by A and reduces to the all-ones column at 1. Clear its denominators by a polynomial equal to 1 at 1. Now on any one-lane binary tape a with arbitrarily long runs of both colors, set u_r=v_r(S)a and interleave. All outputs vanish, and every lane agrees with a on the interiors of its long runs.

For one row, this only requires dividing out the minimum q-valuation of its nonzero entries, then evaluating their sum at 1. For example, (1,1) and (1+q,1) separately can each vanish on a tape with both long runs. As a bank they cannot: their XOR is q times the first lane. Taking only the unprocessed rank at S=1 misses this joint protection. Any full-column-rank bank is protected, even if every entry vanishes at S=1.

## Translation to the dyadic Gilbreath parity triangle

Let B be the lower triangular binomial transform over F₂. It is involutive and preserves eventual periodicity both ways: rational generating functions transform by the substitution z/(1-z) and the prefactor 1/(1-z). Also S B=B(1+S), directly by Pascal. Consequently a time-filtered bank on the observed phases is still polynomial in S on the source lanes before B: **replace every observed-time shift by 1+S**. The same bank test applies; blind outputs stay zero, while a source certificate gives at least one nonperiodic observed coordinate.

At P=2, write N=B(u₀+u₁) for the nonterminal phase and T=B(q u₀) for the terminal phase. The two observed reads N and N+T are individually blind in the synthetic model, but their bank is protected. In addition T+S N is a single protected mixed read: it equals B(q u₁). The last example explains why a uniqueness claim for unshifted masks does not extend to shifted filters.

[Shiu's congruent-prime strings](https://doi.org/10.1112/S0024610799007863) supply both colors for the actual odd primes modulo four. The theorem gives a nonperiodicity certificate for protected reads in the actual parity triangle. A blind read need not vanish on actual primes, and detected parity does not supply an eventually binary integer wall, a uniform pulse gap, a cooling-rate bound, or a proof of Gilbreath. In particular, a long run of either input color gives arbitrarily long zero stretches in any source read containing a factor q; it is the pre-difference witness, not the observed pulse frequency, that supplies this argument.

## Exact replay

All 4,096 two-lane, two-read matrices of degree at most two: 3,978 protected, 118 with a joint polynomial annihilator of degree at most two reducing to (1,1). For rank one the first nonzero row, divided by the common q-power, spans the local saturated row module; rank two gives the full row space. Independently enumerate polynomial annihilators below.

```js
const mul=(a,b)=>{let c=0;while(b){if(b&1)c^=a;a<<=1;b>>=1;}return c};
const v=a=>{let n=0;while(a && !(a&1)){a>>=1;n++;}return a?n:Infinity;}; // polynomials written in q=1+S
let protectedCount=0,killed=0;
for(let a=0;a<8;a++)for(let b=0;b<8;b++)for(let c=0;c<8;c++)for(let d=0;d<8;d++){
 const [r,s]=(a||b)?[a,b]:[c,d], m=Math.min(v(r),v(s));
 const protectedBank=!!(mul(a,d)^mul(b,c)) || (!!(r||s) && (((r^s)>>m)&1)===1);
 let kill=false;
 for(let x=1;x<8;x+=2)for(let y=1;y<8;y+=2)
   if(mul(a,x)===mul(b,y)&&mul(c,x)===mul(d,y))kill=true;
 if(protectedBank===kill)throw Error([a,b,c,d]);
 if(kill)killed++;else protectedCount++;
}
console.log({protectedCount,killed});
```
