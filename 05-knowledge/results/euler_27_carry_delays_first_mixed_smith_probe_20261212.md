# A 27-stage valuation carry hides the first mixed Smith probe

The short odd-Moore examples can be made to hide from **every** powered test up to an arbitrarily large cutoff, even if the observer may mix primes and take arbitrary operator powers. The mechanism is a delayed p-adic carry in one coordinate and two independent marks in the other coordinates.

Let p,q,s be distinct odd primes, a≥1, and let [n] denote a cycle of length n. Use [u][v]=[uv] only as notation for the following signed construction:
```
D = (p[p^a] − (p+1)[p^(a+1)] + [p^(a+2)]) · ([q]−[1]) · ([s]−[1]).
```
Positive and negative signed coefficients give two actual disjoint unions of odd cycles, each of size
```
    p^(a+1)(p+1)(q+1)(s+1).
```
No length one occurs. The two powers p^a and p^(a+2) carry positive coefficients p and one; their total state weight equals that of the middle term. Each q/s bracket has two disjoint sides, so expanding multiplies the common mass by (q+1)(s+1).

**Sharp probes.** The least d for which the Smith forms of (P^d−I)^r can first disagree, over all r≥1, is
```
    min(qs, p^(a+1) q, p^(a+1) s).
```
Power r=2 already distinguishes at that d. In contrast the free ranks differ **exactly** when q and s both divide d and v_p(d)=a+1. Thus the first rational-rank detector is p^(a+1) q s.

In particular take p=3,a=2 and let 27<q<s be odd primes. The mass is **108(q+1)(s+1)** and the first mixed Smith detector is **27q**. Its rational ranks still agree; it reads exactly an s-primary torsion ratio s^(−54(q−1)) in the indicated orientation. The first rational-rank detector is 27qs. Both clocks remain indistinguishable under every single-prime-power probe, regardless of the prime or exponent, and q can be arbitrarily large. Here the same 27 that appeared as a carry scale is literally a **necessary valuation precision**; the corresponding 108 is 4·27, as on the cubic Catalan discriminant slice, but this construction does not identify the two arithmetic objects.

## Proof of the detector

Write i=v_p(d). Powering a cycle m creates gcd(m,d) cycles of length m/gcd(m,d). Its contribution to the free rank (the nullity) of (P^d−I)^r is the powered cycle count, for any r≥1. For the p-rail in D the signed weighted count is
```
    W(i) = p·p^min(a,i) − (p+1)·p^min(a+1,i) + p^min(a+2,i).
```
It vanishes except at i=a+1, where it is −p^(a+1)(p−1). Multiplying by (gcd(q,d)−1)(gcd(s,d)−1) proves the exact free-rank condition.

For each primary prime, a cycle of powered length L contributes the same primary invariant factors as a cycle of length l^v_l(L), plus unit factors. To see this, in the polynomial module over Z_l split x^L−1 into x^(l^v)−1 and the complementary geometric factor. They are coprime over Z_l because the latter reduces at roots of the former to L/l^v, a unit. On the complementary factor x−1 is invertible. Thus to compare every power it is enough to compare the distribution of positive powered valuations at each prime, weighted by their powered cycle counts, and the free rank. At square power a cycle contributes exactly one torsion factor L: put z=x−1 and impose z²=0, so the remaining relation from x^L−1 is Lz=0. In particular any positive-valuation distribution difference is already visible there.

For the **p-primary** read, the q and s brackets both cancel unless q,s divide d. At d=qs the remaining p-valuation rail has three different levels, so it distinguishes. For the **s-primary** read, d cannot contain s or the valuation would be zero; the q bracket contributes only when q divides d, and the remaining factor is W(i). Its first nonzero read is at p^(a+1)q, with the torsion exponent specified above (for p=3,a=2). Likewise the q-primary read first appears at p^(a+1)s. No other prime divides a cycle length. This proves both absolute minimality and attainment of the first probe.

## Replay at one small 27-carry instance

```js
const p=3,a=2,q=29,s=31;
const T=[];
for(const [u,c] of [[p**a,p],[p**(a+1),-p-1],[p**(a+2),1]])
 for(let m=0;m<4;m++)T.push([u*(m&1?q:1)*(m&2?s:1),c*((m===0||m===3)?1:-1)]);
const gcd=(a,b)=>b?gcd(b,a%b):a;
const val=(x,p)=>{let r=0;while(x%p===0){x/=p;r++;}return r;};
function read(d){
 const z=[0,{}, {}, {}];
 for(const [m,c] of T){const g=gcd(m,d),l=m/g;z[0]+=c*g;
  [p,q,s].forEach((t,j)=>{const a=val(l,t);if(a)z[j+1][a]=(z[j+1][a]??0)+c*g;});
 }return [z[0],...z.slice(1).map(w=>Object.fromEntries(Object.entries(w).filter(([k,v])=>v)))];
}
for(let d=1;d<27*q;d++)if(JSON.stringify(read(d))!=="[0,{},{},{}]")throw Error("early probe");
if(JSON.stringify(read(27*q))!==JSON.stringify([0,{},{},{1:-54*(q-1)}]))throw Error("first probe");
for(let d=1;d<27*q*s;d++)if(read(d)[0])throw Error("early rank");
if(read(27*q*s)[0]!==-54*(q-1)*(s-1))throw Error("first rank");
```

## A converse and optimality at any prescribed first rank depth

Fix the prime bank {p,q,s} and allow q and s each only to exponent zero or one, while the p-exponents are unrestricted. Every pair hidden from all single-prime Smith probes is forced into the form C(X)(Y−1)(Z−1), with C(1)=0: the two-variable projections retaining p,q or p,s eliminate the Y=1 or Z=1 parts, and the q,s projection then imposes C(1)=0. Equal state mass imposes C(p)=0; no fixed sites imposes c_0=0, where C(X)=sum c_j X^j.

For the p-precision i put W(i)=Σ_j c_j p^min(i,j). The exact discrete selector is
```
    (W(i)−W(i−1))/(p^(i−1)(p−1)) = Σ_(j≥i)c_j   for i≥1.
```
In particular any finite rank waveform W is realizable in this bank iff W(0)=W(1)=0 and each successive difference is divisible by p^(i−1)(p−1); read the right side as a tail, recover c_i by subtracting the next tail, and use W eventually zero for C(p)=0. The rank waveform here is the signed nullity divided by (q−1)(s−1), at probes with q and s present. Thus indirect smaller reads don't choose the missing ternary carry; the discrete derivative of a complete read does.

For any prescribed *first nonzero* rank depth b≥2, our three-term pair is **smallest in this entire bank-restricted class**, not merely the smallest one-shell construction. In fact W is zero for every i<b, so the selector forces c_0=⋯=c_(b−2)=0 and c_(b−1)≠0. Factor C(X)=X^(b−1)R(X). The polynomial R has nonzero constant and vanishes at 1 and p. If deg R≥3 its top term alone costs at least p^(b+2) states in one of the two p-rail signs, strictly larger than p^b(p+1). If deg R≤2 it is a nonzero integral multiple of (X−1)(X−p)=X²−(p+1)X+p. Its least one-sided p-rail mass is exactly p^b(p+1). Multiplication by the two q,s brackets multiplies that mass by (q+1)(s+1), proving the exact physical optimum and uniqueness up to exchange.

On this restricted class, 9 is the first possible genuine isolated ternary rank depth (b=2). The 27-depth pair (b=3) is the next exact extremizer, and its coefficient p^b(p+1)=108 is forced by the integral optimization, not merely recognizable from the discriminant analogy.
