# One omitted Collatz boundary: exact winding precision

This fills [Weil's missing-midpoint test](https://github.com/eliottcassidy2000/math/blob/6bedb4103e6c120c1e26542692262629db375038/research/weil-collatz-unrestricted-ternary-checkpoint-composition-fibers.md). It uses the two-hop affine carry rather than multiplying separate return-clock savings. Fix either sign, an original ternary precision \(3^E\), and the full time \(K\) of two odd hops. Put \(P=2\cdot3^{E-1}\). One family previously identified by both low hop residues consists of
\[
(a,b)=(a_0+Pj,\ b_0+P(C-j)),\quad 0\le j\le C,\quad K=a_0+b_0+PC.
\]
The middle checkpoint is omitted. Here the low residue pair \(a_0,b_0\) is supplied; if it is not, competing residue pairs must also be tested.

An input residue modulo \(3^S\) and a terminal residue modulo \(3^B\) recover exactly the class of \(j\) modulo \(3^d\) on this named family, where
\[
d=\max(0,\min(B,S+2)-E).
\]
Thus the two reads identify every possible placement iff \(3^d>C\). In particular a single extra period (\(C=1\)) needs no middle read: reading the endpoint one trit deeper suffices, with the original input precision. At fixed original input precision \(S=E\), arbitrarily many extra terminal digits cannot distinguish more than \(j\bmod9\); further digits can be absorbed by the unknown seed.

## Proof

The two-hop map is
\[
y_j(x)=2^{-K}(9x+\epsilon(3+2^{a_0+Pj})).
\]
For a common formal input and different \(j,j'\), the difference of terminal carries has valuation
\[
v_3(y_j(x)-y_{j'}(x))
=v_3(2^{P(j-j')}-1)=E+v_3(j-j')
\]
by lifting the exponent (negative exponents are units). If the input is known only modulo \(3^S\), varying it fills exactly the endpoint coset modulo \(3^{S+2}\) with this carry. The terminal precision \(3^B\) therefore separates different choices precisely when their constant parts differ modulo \(3^{\min(B,S+2)}\). This proves both directions. Any finite matching residues in an aliased class occur in genuine positive integer paths: impose the required seed residue from the affine equation, then independently impose the exact two-hop parity cylinder by CRT, appending terminal oddness in that cylinder. The same argument with two particular choices proves sharpness of the first extra trit.

If a named common suffix of \(u\) more odd hops intervenes before the terminal read, both the carry-difference slot and the unknown seed term shift up by \(u\) valuations. Replace \(B\) by \(B-u\) in the formula. Extra reads of that same transported two-hop register never contribute independent winding digits.

## Exact residue replay

```js
const mod=(x,m)=>(x%m+m)%m;
const pow=(a,n,m)=>{let r=1n;while(n){if(n&1n)r=r*a%m;a=a*a%m;n>>=1n;}return r;};
let checks=0;
for(let E=1;E<=5;E++)for(let S=0;S<=E+3;S++)for(let B=1;B<=E+5;B++){
 const P=2n*3n**BigInt(E-1), m=3n**BigInt(Math.min(B,S+2));
 const d=Math.max(0,Math.min(B,S+2)-E), J=3n**BigInt(d);
 for(let j=0n;j<30n;j++)for(let k=0n;k<j;k++){
  const x=pow(2n,1n+P*j,m),y=pow(2n,1n+P*k,m);
  if((mod(x-y,m)===0n)!==((j-k)%J===0n))throw Error("winding slot");
  checks++;
 }
}
console.log(checks);
```
