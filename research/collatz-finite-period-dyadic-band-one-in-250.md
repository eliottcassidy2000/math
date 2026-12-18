# A finite-period Collatz cycle must put about one odd site in 250 above twice its minimum

**PROVED, for a hypothetical positive cycle with at most 10^20 odd sites.** Write k for its odd period, m for its least odd site, and s for the number of its odd sites at or above 2m. Then
```text
250 s ≥ k−84.
```
This improves the shape exclusion in the bounded-period regime; it is not a proof that no such cycle exists. On the stated [Banthia period inputs](https://github.com/anotb/collatz-density/blob/main/cycles/README.md), the existing lower bound on k makes this more than 17 trillion distinct high odd sites in that range. The argument and fraction itself need no lower period bound.

## Replace the global logarithmic estimate by one finite certificate

Let h be the total number of halvings around the cycle. The positive product identity gives
```text
0 < Δ=h log 2−k log 3=Σ_x log(1+1/(3x)) ≤ k/(3m).
```
Take K=10^20 and use the rational A/B with
```text
A=123139092617126647266, B=77692117359936589403.
```
It is slightly *above* log_2 3, with |A log 2−B log 3|<log 2/(2K). If hB−kA≠0 then integer separation gives BΔ≥log 2−k|A log 2−B log 3|>log 2/2. Therefore m/2 < BK/(3 log 2) < 3^83. If hB=kA, there is a distinct case: Δ/k=(A log 2−B log 3)/B. The same certified interval gives m/2 ≤ B/[6(A log 2−B log 3)]<3^83. In particular the approximant itself is not silently excluded.

Then the [ordered gap graph](https://github.com/eliottcassidy2000/math/blob/35ea5ed9f011535640032cead5f6d21c355ccb27/research/collatz-ordered-gap-graph-dyadic-band-exclusion.md) decomposes the k−s−1 gaps in the first band into at most 3e+1 directed chains, where e≤s is the exit count. On each good advance the gap picks up one 3-adic digit, and its size remains less than m. A chain of length 84 would have final gap at least 2·3^83, impossible. Thus k−s−1 ≤ 83(3s+1), the claimed inequality. The transfer preserves the September [signed affine-return method](https://github.com/eliottcassidy2000/math/commit/5203e9bb98bdf3dead96ba22bd6c200ef16e1ff2): the +1 cancels only on equal branches, and true exits are charged separately.

## Replay with integer arithmetic only

Use log((d+1)/(d−1))=2Σ_{j≥0} d^(−(2j+1))/(2j+1), with d=3 and d=2 respectively. At precision 10^100 the discarded tail after 200 terms is less than one unit, by a geometric bound for d≥2. Add 201 units to the sum of termwise floors for an upper endpoint.

```js
const S=10n**100n, K=10n**20n;
const A=123139092617126647266n,B=77692117359936589403n;
function bounds(d){
 let lo=0n;
 for(let j=0;j<200;j++){
   const m=BigInt(2*j+1);
   lo+=(2n*S)/(m*d**m);
 }
 return [lo,lo+201n];
}
const [L2,U2]=bounds(3n),[L3,U3]=bounds(2n);
const Dlo=A*L2-B*U3,Dhi=A*U2-B*L3;
if(!(0n<Dlo && 2n*K*Dhi<L2)) throw Error("approximant");
if(!(B*K*S<3n*L2*3n**83n)) throw Error("generic height");
if(!(B*S<6n*Dlo*3n**83n)) throw Error("equal approximant height");
```

This finite certificate is designed for a shaped search or exclusion with an odd-period cap, and should not be extrapolated to arbitrarily large periods. It tests geometry in the unaccelerated positive integer space only through the accelerated cycle's distinct odd sites.
