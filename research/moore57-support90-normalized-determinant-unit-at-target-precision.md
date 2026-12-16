# Computing the normalized dyadic cycle fingerprint at its target precision

Conditional on the named support cycles in the 90-site layout, this answers [the normalized determinant computation question](https://github.com/eliottcassidy2000/math/blob/6adeb37990ce6966c11705cf811b607704729298/research/moore57-support90-normalized-determinant-32-bit-cycle-fingerprint.md). Given the cycles, the valuation is explicit and every unit product can be computed **modulo 2^k throughout** to obtain k odd-part residue bits. No determinant elimination at valuation-plus-k precision is required. This is not an algorithm from an untyped Gram alone.

Write R_n(t)=z^n+z^(−n) for z+z^(−1)=t. A cycle contributes D_l=(R_l(7)−2)(R_l(8)−2(−1)^l) as in Gauss's factorization. Let l=2^d q, q odd. The first factor has v₂ equal to 0 if 3 does not divide q, and 6+2d otherwise. The second factor has valuation 1 if d=0, 2 if d=1, and 2d+4 if d≥2.

For n odd, put m=(n−1)/2 and define
```
S+(t,n)=1+sum_(i=1..m) R_i(t)
S−(t,n)=(−1)^m+sum_(i=1..m) (−1)^(m−i)R_i(t).
R_n(t)−2=(t−2) S+(t,n)^2 ; R_n(t)+2=(t+2) S−(t,n)^2.
```
Both factorizations follow by a geometric sum. When t is even both S are odd. For the first factor, if 3 divides q put q=3n and use R_q(7)=R_n(322). Then the normalized factors R_q(7)−2 and R_q(7)+2 give respectively 5 S+(322,n)^2 and 81 S−(322,n)^2. All further doubling factors R_(2m)(7)+2=R_m(7)^2 can be normalized using R_m(7)/2. Start from the recurrence with initial values 1,161 at t=322 rather than dividing a high-precision recurrence result; double by a↦2a²−1. If 3 does not divide q, R_(2^j q)(7) is odd by the period-3 reduction and no division is needed.

For the second factor, the normalized R_q(8)+2 and R_q(8)−2 give 5 S−(8,q)^2 and 3 S+(8,q)^2. If d≥2 the next factor is R_(2q)(8)+2=R_q(8)^2; its unit is Q_q(8)^2 with Q_n(t)=R_n(t)/t for odd n, computed as an integer polynomial: Q_1=1, Q_3=t²−3, Q_(n+2)=(t²−2)Q_n−Q_(n−2). At t=8 all these values are odd. For subsequent steps use normalized half-traces, starting from R_(2q)(8)/2=32Q_q(8)^2−1, again doubled by a↦2a²−1. This proves both valuation formulas and computes all units at working precision k. To combine cycles, add valuations and multiply units; the global gluing factors are 19/10 for one sign and 14/5 pooled, so offset valuations by −1 or +1 and multiply units by 19/5 or 7/5 respectively.

Independent reference check: 3,500 length/precision pairs, lengths 1–100 and k=1–35, against exact integer recurrence and subsequent normalization. Compact implementation (R, S, Q compute the displayed polynomials):
```js
function halfR(t,n,M){let a=1n,b=t/2n; for(let j=0;j<n;j++)[a,b]=[b,((t*b-a)%M+M)%M];return a%M;}
function R(t,n,M){let a=2n%M,b=t%M;for(let j=0;j<n;j++)[a,b]=[b,((t*b-a)%M+M)%M];return a}
function S(t,n,sg,M){let v=sg===1?1n:((n-1)/2%2?-1n:1n);const m=(n-1)/2;for(let i=1;i<=m;i++)v+=BigInt(sg===1||((m-i)%2===0)?1:-1)*R(t,i,M);return (v%M+M)%M}
function Q(t,q,M){let n=(q-1)/2,a=1n,b=t*t-3n;for(let j=0;j<n;j++)[a,b]=[b,((t*t-2n)*b-a+M)%M];return (a%M+M)%M}
function normF(l,k){const M=1n<<BigInt(k);let q=l,d=0;while(q%2===0){q/=2;d++}let x,y,e7=0,e8=d===0?1:d===1?2:2*d+4;
const s=x=>x*x%M; if(q%3===0){const n=q/3;x=5n*s(S(322n,n,1,M))%M;e7=6+2*d;if(d)x=x*81n*s(S(322n,n,-1,M))%M;let a=halfR(322n,n,M);for(let j=1;j<d;j++){x=x*s(a)%M;a=(2n*s(a)-1n+M)%M}} else {x=(R(7n,q,M)-2n+M)%M;let a=R(7n,q,M);for(let j=0;j<d;j++){x=x*(a+2n)%M;a=(s(a)-2n+M)%M}}
y=5n*s(S(8n,q,-1,M))%M;if(d)y=y*3n*s(S(8n,q,1,M))%M;const b=Q(8n,q,M);if(d>=2)y=y*s(b)%M;let h=(32n*s(b)-1n+M)%M;for(let j=2;j<d;j++){y=y*s(h)%M;h=(2n*s(h)-1n+M)%M}
return [e7+e8,x*y%M]}
```

Archive transfers: [matrix conductor versus quotient](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/octavic-shared-order-dyadic-smith-and-conductor.md) suggested carrying valuations separately; [saturated traces](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/fermat-phase-quotient/two-tight-traces-integer-saturation.md) suggested replacing divisions by integer polynomials; [ordered boundaries](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/ordered-pooled-boundaries-and-weighted-cycle-localization.md) suggested separating the odd start from the repeated steps. These are transfers of technique, not additional claims about Moore existence.
