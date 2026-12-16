# Odd quartic payments cost sixteen flips globally; sixteen also pays a unit

Let A,B be disjoint finite sets of integer addresses and suppose the signed binomial moments vanish through grade three. Write C for the grade-four payment. If C is odd, then |A|=|B|≥8. This theorem imposes no slab, parity, or quota restrictions. It sharpens the [eight-flip parity obstruction](https://github.com/eliottcassidy2000/math/blob/edadc483d706d0987ecb55cf07499a259937b72c/research/gilbreath-eight-flip-quartic-resonance-parity.md) and supplies a global lower bound for the [ten-slot odd bank](https://github.com/eliottcassidy2000/math/blob/b4a8f6ec31e303655be79774512e1f27e9e6bcde/research/gilbreath-two-slab-first-odd-quartic-length-ten.md).

## Lower bound: the residue multiplicity must change by at least eight

Put n=|A|=|B|. Newton's identities give the same first three elementary symmetric coefficients, and the fourth elementary difference is −6C. Thus the monic root polynomial difference R=P_A−P_B has degree n−4 with leading coefficient of 2-adic valuation exactly one. For n<4 the lower moments instead force identical multisets.

Let a,b be the odd-root counts. Equal square sums modulo 4 give a≡b mod 4. If a≠b then R mod 2 is nonzero, because the individual root polynomials reduce to X^(n−a)(X−1)^a and X^(n−b)(X−1)^b. Its degree is ≤n−5 since the coefficient in degree n−4 is even. The common factor of the individual reductions has degree n−|a−b|; it divides the nonzero difference. Consequently |a−b|≥5 and hence ≥8. This already implies n≥8.

If a=b, R is even and R/2 mod 2 has degree exactly n−4. Center at either parity p∈{0,1}, and let m be the common root count in that class. Coefficients of degree j≤m in the expansion of either root polynomial at p are divisible by 2^(m−j), because it takes at least m−j constant terms from the same-parity root factors. Hence the reduction of R/2 has a zero there of multiplicity at least max(m−1,0). Summing both multiplicities gives at least n−2, contradicting its degree. Thus odd quartic payment always changes the number of odd sites by at least eight. At minimum cost all additions must use one parity and all deletions the other.

## Exact 16-site unit from two four-tuples

Choose the even radii E=(36,54,72,76) and the odd radii O=(35,59,65,79). Both squared sums are 15172. The fourth-power sums are 70418704 and 70418692, a difference of 12. Around any integer center z≥79, add z±E and delete z±O. Mass and centered odd moments vanish by reflection; the centered square moment is zero. The centered quartic moment is 24, giving binomial payment +1. No site repeats. The two half-slabs [z−79,z−35] and [z+35,z+79] each keep their quota. In particular both the minimum for any odd payment and the minimum for a unit are exactly 16.

An exhaustive integer search among strictly positive distinct radii at most 79 gives only these sorted tuples with fourth-power difference ±12 and equal square sums. For direct verification, the two squared sums suffice with the stated fourth-power difference; no search or assumptions about prime gaps are needed for the theorem.

```js
const H=79,B=200000000, bank=new Map(), hits=[];
function scan(p,f){
 for(let a=p||2;a<=H;a+=2)for(let b=a+2;b<=H;b+=2)
 for(let c=b+2;c<=H;c+=2)for(let d=c+2;d<=H;d+=2){
  const w=[a,b,c,d],sum=k=>w.reduce((v,x)=>v+x**k,0);
  f(w,sum(2),sum(4));
 }
}
scan(0,(w,s,q)=>{const k=B*s+q, z=bank.get(k)??[];z.push(w);bank.set(k,z)});
scan(1,(w,s,q)=>{for(const d of [-12,12])for(const v of bank.get(B*s+q+d)??[])hits.push([v,w,s,d])});
if(JSON.stringify(hits)!=="[[[36,54,72,76],[35,59,65,79],15172,12]]")throw Error("unit search");
```

This provides a reusable frozen sign bank. Finding a legal unreserved translate on the actual current board is a separate problem.
