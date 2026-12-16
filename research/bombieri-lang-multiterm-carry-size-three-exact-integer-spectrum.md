# The original coefficient gate at size three has no multi-term integer holes

This follows the [actual two-term multiplication-table rule](https://github.com/eliottcassidy2000/absolute-shtuka/commit/aad2d29cbf91748cfe57c672b9c5a9ed99c0ae80). The result extends the exact spectrum at **size g=3** to every positive carry degree D<=3, including D=1 where three- and four-term fibers occur. It also proves a general sufficient valuation condition under which extra terms cannot enlarge the integer spectrum.

The original [M51105 integer gate](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-04/src/P/M51105.lean#L19-L26) sets mass at most 2^g. [M48547](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-04/src/P/M48547.lean#L15-L16) applies that to an annihilator of each individual coefficient. [M33179](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-04/src/P/M33179.lean#L18-L19) imposes this test coefficientwise on a degree-bounded relation, feeding the vanishing set in [M70673](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-04/src/P/M70673.lean#L20-L24). This note uses that literal predicate at the marked tuple (X,Y)=(t,Ct^D), not an assumed height bound on the whole polynomial. Here t is transcendental over the coefficient field.

## Endpoint factorization from all-term valuation control

Write h=2^g−1. After dividing off the initial power of the indeterminate, an integer annihilator of an allowed nonzero coefficient α has nonzero constant and leading terms A_0,A_N of absolute value at most h. At any extension of the normalized p-adic valuation, if v_p(α)>0, then v_p(A_0)>=v_p(α): the positive-degree terms all have valuation at least v_p(α). If v_p(α)<0, apply the same argument to the reciprocal polynomial, giving v_p(A_N)>=−v_p(α). Thus abs(v_p(α))<=B_p, where B_p=floor(log_p h). The same annihilator can be kept for all primes.

Any vanishing marked fiber, after dropping zero leading coefficients and dividing off the first power of C, gives
```
alpha_0 + alpha_1 C + ... + alpha_m C^m = 0,  alpha_0 != 0.
```
All alpha_i are individually admissible (some may be zero). If any prime p>h divides C, the first coefficient is a p-adic unit while all other summands have positive valuation. This is impossible.

Suppose instead that for every p dividing C its exponent e_p is at least B_p. Fix an extension of v_p to the coefficient field for each prime separately. The positive-index summands have valuation >=e_p−B_p>=0, so u=v_p(alpha_0)>=0. If u>=e_p, allocate all e_p powers of p to A_0 of alpha_0. If u<e_p, every term of index at least 2 has valuation >=2e_p−B_p>=e_p>u. Thus alpha_1 cannot vanish and has valuation u−e_p. Allocate floor(u) powers to A_0 of alpha_0 and e_p−floor(u) to A_N of alpha_1. This argument allows nonintegral valuations; the integer endpoint coefficients carry at least the assigned powers. All primes use the same two endpoint integers from the fixed annihilators. We have factored C into a divisor of each endpoint, so both factors are <=h. If alpha_1=0, the second case never arises and all C divides A_0. Conversely a factorization C=u v with u,v<=h realizes Y/v−u X^D in the actual gate. In this valuation regime the multiplication table is therefore exact **regardless of the number or algebraic degrees of terms**.

## Full size-three spectrum, including D=1

At g=3, h=7. The archimedean endpoint bound is C<=49: admissible nonzero complex coefficients have modulus between 1/7 and 7 by applying the endpoint root bound and its reciprocal, and the leading term cannot cancel the finite geometric tail for C>=50. Among the positive integers <=49 not in the 7-by-7 multiplication table, those with no prime factor above 7 are exactly 27, 32, 40, 45, 48. Each meets e_p>=B_p on every prime factor, so the preceding theorem excludes all five, even with three or four algebraic terms. Thus all D=1,2,3 have the very same 25 admitted multipliers.

```js
const h=7,A=new Set();
for(let a=1;a<=h;a++)for(let b=1;b<=h;b++)A.add(a*b);
const holes=[];
for(let C=1;C<=h*h;C++)if(!A.has(C)){
 let n=C,ex=[];
 for(let p of [2,3,5,7])if(n%p===0){
  let e=0;while(n%p===0){n/=p;e++;}
  let B=0,q=1;while(q*p<=h){q*=p;B++;}
  ex.push([p,e,B]);
 }
 if(n===1){if(ex.some(([,e,B])=>e<B))throw Error("unresolved");
  holes.push(C);}
}
if(A.size!==25||holes.join()!=="27,32,40,45,48")throw Error("spectrum");
```

A second uniform exclusion covers the high band h(h−1)+3 <= C < h², even when some e_p<B_p. Let h>=3 and let R>0 satisfy R²−(h−1)R−1=0. An irrational coefficient has modulus between 1/R and R: in its annihilator, reserve one unit of mass for the constant term and bound all other lower powers by the next-to-leading power. Apply also to its reciprocal. For a fiber polynomial in the high band, the leading coefficient must have modulus <=h/(C−1)<1/R, hence is necessarily ±1/h. Normalize its sign to +. The next coefficient lies within h/(C−1) of −C/h. Since C/h−h/(C−1)>R, that coefficient is rational; the only admissible rational of absolute value >R is ±h, so it is −h. Combine these terms. The new leading coefficient is −(h²−C)/h. If h²−C>=2 this immediately exceeds the entire remaining geometric tail. If h²−C=1, the leading magnitude is again 1/h with opposite sign and the same forced-cancellation step repeats. Finite termination precludes vanishing. The inequalities follow from R<h−1+1/(h−1), h>=3 and the stated lower bound on C. The top endpoint C=h² does have the usual binomial witness.

Adjacent corpus: [weighted support compression](https://github.com/eliottcassidy2000/abstract-structures/commit/bd6eaf7e658f7c597ff382c88cf16d412efa0887) separates the availability of many terms from which direction they can actually change; the [invisible Ferrers reserve](https://github.com/eliottcassidy2000/absolute-shtuka/commit/a3fab79529eeeb63dafbdc2ec50e44d7e9397665) gives a different integral model in which an extra term really helps. Three archive lenses: [the Euler product for binary graph half-characteristics](https://github.com/eliottcassidy2000/math/commit/6ac1e7b6523714434e3665b0301f80580f79d087), [the Zeckendorf–Ferrers Hodge cube](https://github.com/eliottcassidy2000/math/commit/9c60df9578d1259b6a6baa1a578891c0e9a8c9be), and [the archived Skolem–Mahler–Lech valuation discussion](https://github.com/eliottcassidy2000/math/commit/3499cbc96ae2de0889d1aabfa1872f4718febd4d). None is used as an external premise. The larger multi-term spectrum with under-threshold prime exponents and the general source ideal remain open.
