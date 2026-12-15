# One original Roth terminal packet admits a whole bounded payload space

Fourier’s [first carry packet](https://github.com/eliottcassidy2000/absolute-shtuka/blob/26b3ad05867960da73e0d038eda322dbc094b777/sources/project11-roth-first-carry-mark-fits-actual-terminal-rows.md) uses the original powered-head witness as a unit denominator. The same argument admits all bounded polynomial payloads at once, with mixed jets along both marked axes. This establishes single-prime membership in the original spaces in the positive-input source branch; it does not identify an arithmetic lattice across primes.

## The packet
Use the original parameters and point weights, with n≥2, d≥3, e=32nd²(t+1), k=6h+e+8(d+2), E=K+e, s=1/E and comparison scale λ. We have E≤h from [M75506](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M75506.lean#L122-L125) and the definition of the height constructor in [M74725](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M74725.lean#L8-L14). Set
```
L = floor(2h / (d(E+1))),       k' = k−L−1.
```
For *every* polynomial Q of ordinary normalized Witt weight ≤L, the original terminal second-stage intersection contains the coefficients
```
[a^(i p^(n−2)) b^(j p^(n−2))] Φ_(a,b)(P0 Q),       i,j≥0, i+j≤d,
```
with one common P0 and the same selected eligible p>k. Here P0 is the literal lift of (XY)^(2h). The substitution acts by X↦(1+[a])X, Y↦(1+[b])Y, Z↦Z+F(X',Y')−F(X,Y). At the marked graph point, division by the unit value of P0 reads the corresponding coefficient of Φ_(a,b)(Q) without changing either slot. This is a linear polynomial packet, not linear independence of its values at a single point.

## Source audit
[M46983](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M46983.lean#L221-L296) supplies an explicit expression in each new branch, then constructs the intersection before inserting it into the sum. The multiplier is attached outside the prior stage: place every term of each branch expression next to Q, not Q inside the prior stage. The graph is the whole Witt relation, not just its thin diagnostic. [M10971](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M10971.lean#L25-L44) obtains the avoidance integer D by applying its bad-reduction lemma to d and F before using k to bound the height. Thus tightening the internal cap does not require a new blocker or a new chosen prime. Keep the original selector in [M07083](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M07083.lean#L126-L247); construct the branch expressions internally with k' and s/4 as in the [paid-flow argument](https://github.com/eliottcassidy2000/absolute-shtuka/blob/26b3ad05867960da73e0d038eda322dbc094b777/sources/project11-roth-source-slack-admits-powered-axis-jets.md). Since L≤h/6, k' still satisfies 5h+e≤k' and (2d)³≤k'. The original point weight bounds at scale s/4 suffice independently of Q.

## Cap calculation
The X- and Y-flows commute identically: the Z increments telescope. Expand them successively. Their [full-depth coefficient tolls](https://github.com/eliottcassidy2000/absolute-shtuka/blob/26b3ad05867960da73e0d038eda322dbc094b777/sources/project11-roth-full-depth-witt-flow-fixed-rows-and-weight-toll.md) therefore add, including both costs in every Leibniz split. The two extraction indices are less than p^(n−1) since i+j≤d<p. Every marked stage factor is constant up to that order on its axis, and the relation vector is fixed at all orders. P0 has no nonconstant coefficients in this rectangle either.

The ordinary toll is at most d(d−1)/p<1. The ordinary outer price L+1 is covered by k−k'. In discounted units every slot weight is at most d(1+s)λ times its ordinary weight, so Q costs at most Ld(1+s)λ≤2hsλ. The discounted joint jet toll is at most 5d²λ/(4k)≤5λ/8, since s≤1/4 and k≥2d². This fits in the prior-stage reserve 3λ/4. The new stage has reserve 3hsλ and pays both the payload and the jet, since hs≥1. Apply the bounded transport induction to the prior stage first, then to each outer expression by Leibniz. The output satisfies the two weight cuts and both branch memberships. None of these bounds depends on which Q was chosen. It includes named products and arbitrary mixed donor polynomials of the allowed weight, not only W or its individual powers.

## Limits and next check
This uses a paid outer-multiplier packet, not a low-discount fixed-axis presentation of bare Q. A change in named Smith slots (the [axis-shift comparison](https://github.com/eliottcassidy2000/math/blob/0f59610351eee594268f8d3e12a98b876ec8e6ec/research/heraclitus_roth_axis_monomial_shifts_smith_cycle_interleaving_20261215.md)) can change the normalized coefficient labels without breaking this common denominator at the chosen prime. The remaining test is whether a marked family extends integrally over the comparison bases as p varies, with an arithmetic height bound. A vanishing statement about the terminal space already contradicts the unit P0 in the source, so the coefficient ratios are semantic marked reads, not a new contradiction or a new uniform estimate. No Lean build was run. The [absolute-shtuka target](https://github.com/eliottcassidy2000/each-problem/blob/main/absolute-shtuka/README.md) remains open.

## Exact arithmetic replay
8,125 parameter checks for the cap inequalities, including artificially large admissible K against the weaker estimate E≤h. pLo is only a lower bound on p.

```js
let cases=0;
for(let n=2n;n<=6n;n++)for(let d=3n;d<=27n;d++)for(let t=0n;t<=12n;t++){
 const e=32n*n*d*d*(t+1n),S=2n*(n-1n),H0=(e+S+4n)**(2n*S+2n),K0=(d-1n)*(n+2n)*(e+1n),h=H0+K0+4n*n,k=6n*h+e+8n*(d+2n),pLo=k+1n;
 for(const K of [1n,K0/2n,K0,h/2n,h-e]){
 const E=K+e,L=2n*h/(d*(E+1n)),kk=k-L-1n,j=d;
 if(kk<5n*h+e||kk<(2n*d)**3n)throw Error('constructor');
 if(j*(d-1n)>=pLo)throw Error('ordinary jet');
 // Jet toll is bounded by j*d*(E+1)/(E*pLo) in units of lambda.
 if(4n*j*d*(E+1n)>3n*E*pLo)throw Error('stage one');
 if(L*d*(E+1n)*pLo+j*d*(E+1n)>3n*h*pLo)throw Error('stage two');
 cases++;
 }}
console.log(cases);
```
