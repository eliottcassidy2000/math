# Sparse Hasse reads of a marked additive clock

For a prime p and q≡1 mod p, the D-jet of the prefix 1+(q+u)+...+(q+u)^j mod p^k has exact period p^(k+floor(log_p(D+1))), with the familiar dyadic scalar exception when D=0. All coefficients except the p-power-minus-one orders can be deleted without changing the index equality relation. At residue depth k=1 each retained coefficient is indispensable for a guarantee valid at q=1: choose i+1=p^L>D and j−i=p^r. Then the exact difference mod (p,u^(D+1)) is the single monomial u^(p^r−1). No union of the other coordinate positions sees it.

This is a replacement for reading all terms at one precision, not a claim that an arbitrary nonlinear one-number encoding is impossible. Because the sparse values take (p^k)^(f+1) different possible codewords in principle but only p^(k+f) occur, there are also redundant states; in particular at k=1 this readout is a bijection from one clock cycle to all f+1-tuples of residues. At q=1 those tuples have an explicit inverse: coefficient p^r−1 is binom(j+1,p^r) minus the same coefficient in the initial constant term, i.e. minus 1 for r=0 only. Mod p, Lucas's digit rule then reads the rth base-p digit of j+1. For q≡1 mod p the same formula holds modulo p. Above mod p the geometry of the same-address equality relation persists even though the individual values are not merely independent digits.

[Proof over every prime power, nonunit tails, ramified strides, and application to the Mordell norm denominator](https://github.com/eliottcassidy2000/absolute-shtuka/blob/9280e400f6009270b0e7718f800ba1495df8493a/sources/mordell-prefix-sparse-hasse-jets-and-denominator-contact-ledger.md). The arithmetic application uses a different implication: at nonzero characteristic-zero branch values two distinct prefix candidates with matching values necessarily have different first derivatives. Each sheet therefore has at most one candidate with higher-than-simple contact, regardless of how many cyclic value collisions it has.

Replay of the unit sparse chart (all 780 cases pass):
```js
for (const p of [2,3,5,7]) for (let k=1;k<4;k++) for(let D=1;D<14;D++)
for(let z=-2;z<=2;z++) {
  let q=p*z+1, m=p**k, mod=x=>(x%m+m)%m, H=[];
  for(let h=1;h<=D+1;h*=p) H.push(h-1);
  let B=m*(H.at(-1)+1), s=Array(D+1).fill(0), t=s.slice(); t[0]=1;
  const seen=new Map();
  for(let j=0;j<=B;j++) {
    let a=H.map(h=>s[h]).join(",");
    if ((j<B&&seen.has(a))||(j===B&&seen.get(a)!==0))
      throw Error(JSON.stringify({p,k,D,q,j,B}));
    if(!seen.has(a)) seen.set(a,j);
    t=t.map((v,r)=>mod(q*v+(r?t[r-1]:0)));
    s=s.map((v,r)=>mod(v+t[r]));
  }
}
```
Here the replay omits the constant 1 from every prefix, which shifts a fixed coordinate without affecting any comparison. In Rule 90 language the exceptional exponents are the rows where a single dyadic phase can be inserted or deleted without changing all other selected coordinates. The [fold-67 seam](https://github.com/eliottcassidy2000/math/commit/830a3e0a544bacc63ea0ad4ff0d84c9bc95952f7) is an independent example of recovering just a missing direction, not an equivalence with Rule 90.
