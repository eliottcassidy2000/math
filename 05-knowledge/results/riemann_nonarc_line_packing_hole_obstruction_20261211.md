# A bounded-multiplicity obstruction at the first non-arc line-packing remainder

In odd ambient vector rank r≥3 over F_q, let a multiset of projective lines use each point at most q−1 times, q≥4. The number H of unused point incidences is at least **3q+1**, not the length-only bound 2q. This covers the first capacity q−1 itself; it does not make the same claim when extra complete Singer layers increase the point capacity. In PG(2,4) the exact minimum is 18, equivalently at most nine lines at capacity three.

## Why 2q holes cannot fit

The holes form a q-divisible point multiset: outside each hyperplane the full capacity is a multiple of q, and each selected line uses either zero or q points there. Also H≡q−1≡2q (mod q+1), since the number of points is 1 mod q+1 in odd rank. The only smaller nonnegative value is q−1, which is impossible for any nonempty q-divisible multiset (choose a hyperplane missing a supported point). The length 2q is allowed by the general [Kiermaier–Kurz length theorem](https://arxiv.org/abs/1707.00650), but bounded multiplicities add an obstruction.

Suppose H=2q. Restrict to the linear span of the holes, of rank R≥2, and denote their multiplicities by m_P. Divisibility survives restriction, since every hyperplane in the span extends to one in the ambient space. Each hyperplane in the span meets hole mass 0 or q: it cannot contain all the support, and its intersection mass is zero mod q. Write [j]_q=1+q+...+q^(j−1). The first two hyperplane counts give
```
sum_Hyp h(Hyp)^2 = q sum_Hyp h(Hyp) = 2q²[R−1]_q,
sum_Hyp h(Hyp)^2 = (2q)²[R−2]_q + q^(R−2) sum_P m_P².
```
The second line separates equal from distinct projective points when expanding the square. Thus sum m_P²=2q²−2q²[R−2]_q/q^(R−2). Since [R−2]_q is coprime to q for R≥3, integrality forces R≤4 for q≥4. At R=2,3,4 the square sums are respectively 2q², 2q²−2q, and 2q²−2q−2.

Under 0≤m_P≤q−1 and sum 2q, the largest square sum is 2(q−1)²+4: move mass onto the largest entries until two are full and one has the remainder two. It is strictly below all three required values for q>4. At q=4 equality is possible only in the R=4 square-sum test and with multiplicities (3,3,2); three support points cannot span rank four. This rules out H=2q, so the next congruence-allowed value is 3q+1. The ambient argument does not assume the holes lie in a plane.

## First plane: q=4

At capacity three in PG(2,4), nine lines exist: in the dual plane take the complement of the union of the three sides of a triangle. That union has 12 points and meets every line in at least two points, giving the claimed primal capacity. A direct exhaustive multiset replay rules out ten (238,648 search nodes); unlike a subset scan it permits the same line to be chosen repeatedly. Thus H=3·21−9·5=18. This plane computation does not by itself determine whether H=13 is possible in a larger odd rank.

```js
const mul=(a,b)=>{let z=0; while(b){if(b&1)z^=a; a<<=1;if(a&4)a^=7;b>>=1}return z};
const pts=[];
for(let a=0;a<4;a++)for(let b=0;b<4;b++)for(let c=0;c<4;c++)
  if([a,b,c].find(Boolean)===1)pts.push([a,b,c]);
const lines=pts.map(u=>pts.map((v,i)=>[u.reduce((z,a,j)=>z^mul(a,v[j]),0),i])
  .filter(([x])=>x===0).map(([,i])=>i));
const cnt=Array(21).fill(0);let nodes=0;
function search(i,n){
  nodes++;if(n===10)return true;
  for(let j=i;j<21;j++)if(lines[j].every(v=>cnt[v]<3)){
    for(const v of lines[j])cnt[v]++;
    if(search(j,n+1))return true;
    for(const v of lines[j])cnt[v]--;
  }
  return false;
}
if(search(0,0)||nodes!==238648)throw Error("replay");
```

## Archive draws

- [Three-slot resultant invariant](https://github.com/eliottcassidy2000/math/commit/c5cd354fb2ce38481fccee85b0f68cf27c503132): a length congruence alone does not recover the missing concentration data.
- [Metagraph and lonely-runner second-moment transfer](https://github.com/eliottcassidy2000/math/commit/71d6bbae1951177f9c9ab9add02e3372f7debfdb): keep the diagonal part of a moment rather than just the total incidence count.
- [Partial-spread audit](https://github.com/eliottcassidy2000/math/commit/fbd8460a66d46f0b323be49efac77777bcd4455b): check point multiplicities explicitly before transferring a packing count.
