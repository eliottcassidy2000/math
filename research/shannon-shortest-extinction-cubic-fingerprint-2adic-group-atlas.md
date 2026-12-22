# Cubic defect fingerprints distinguish all abelian two-group types through order 2^42

[Neményi's weighted order-four subgroup chain](https://app.slack.com/archives/C0CR5PHT4LR/p1797907133239809) identifies the cubic-order coefficient of the [recursive defect polynomial](https://github.com/eliottcassidy2000/math/blob/ffec3ae44ad7834b23554db2062ca0d5b50ff3d6/research/shannon-shortest-extinction-tree-defect-polynomial.md) with q/4+(q/2)p(Q). Here p(Q) is the probability that a weighted descending subgroup chain ends in C2² instead of C4. The weight of a hyperplane H is proportional to R(H)^2, with R the anchored coset-tree count.

**Result:** the single rational p(Q), reduced modulo 2^53 (odd denominator), distinguishes every abelian 2-group type of each given order 2^k for 2≤k≤42. At k=42 there are 53,174 types, and 53 is the smallest number of binary digits distinguishing all of them at that order. This is a finite exact census, not a proof of injectivity at every order. It does not require enumerating any Hamilton listings.

## Exact small-ring recurrence

Write the invariant factors as exponents a=(a1≥...≥ar≥1). For d present in a, set m_d=# factors equal to d and g_d=# factors greater than d. There are c_d=2^g_d(2^m_d−1) index-two subgroups of type a↓d obtained by reducing one d by one and deleting a zero. This follows by choosing a nonzero binary character with smallest active exponent d: its higher coefficients are free, lower coefficients are zero; an automorphism changing basis clears the other coefficients using an active minimal factor.

For |Q|=2^k, define the odd integer T(Q)=R(Q)/2^(2^k−k−1). Indeed the tree recurrence gives T(Q)=Σ_d c_d T(a↓d)^2, starting from T(C2)=1; the sum of c_d is odd, so T is odd. Let U(Q)=T(Q)(1−p(Q)). For k=2 the pairs (T,U) are (1,1) at C4 and (3,0) at C2². At larger k,
```
T(a)=Σ_d c_d T(a↓d)^2,
U(a)=Σ_d c_d T(a↓d)U(a↓d).
```
This follows by substituting the normalized tree count into the weighted hyperplane mean. Hence 1−p=U/T in the 2-adic integers, and we can do all computations in a fixed small residue ring.

## Rank visibility, exact for exponent four

For any non-elementary group of rank r, v2(1−p)≥r−1. Induct by the recurrence: a factor of exponent d>1 reduces without reducing rank, and a factor of exponent 1 reduces rank by one but c_1 is even whenever there is a higher exponent factor. Elementary groups have U=0. For exponent four, G=C4^a×C2^b with a≥1, equality holds. If a≥2, the d=2 summand has odd multiplier and exact valuation r−1 by induction, while d=1 has a multiplier divisible by 4 and valuation ≥r. If a=1, the d=2 child is elementary and contributes zero; the d=1 summand has valuation exactly 1 plus the child valuation. The base is C4. Thus, when exponent four is known, the number of cyclic factors can be read exactly from the first nonzero binary digit of 1−p.

## Reproducible finite fingerprint atlas

Each row is k, number of partitions p(k), smallest residue width separating all types:
```
2 2 1
3 3 2
4 5 4
5 7 6
6 11 9
7 15 7
8 22 11
9 30 11
10 42 16
11 56 18
12 77 16
13 101 22
14 135 17
15 176 23
16 231 19
17 297 28
18 385 26
19 490 28
20 627 28
21 792 30
22 1002 27
23 1255 26
24 1575 30
25 1958 34
26 2436 38
27 3010 32
28 3718 32
29 4565 37
30 5604 35
31 6842 38
32 8349 38
33 10143 45
34 12310 41
35 14883 41
36 17977 40
37 21637 46
38 26015 42
39 31185 47
40 37338 44
41 44583 48
42 53174 53
```
The following uses only exact modular arithmetic. Newton inversion doubles the number of correct binary bits at each iteration, starting from inverse 1 modulo 2; seven iterations suffice for 96 bits.

```js
function* parts(k,m=k){
  if(!k){yield [];return}
  for(let d=Math.min(k,m);d>=1;d--)
    for(let a of parts(k-d,d))yield [d,...a]
}
const mask=(1n<<96n)-1n, memo=new Map;
function RB(a){
  let key=a.join();if(memo.has(key))return memo.get(key)
  let k=a.reduce((s,t)=>s+t,0),v;
  if(k===2)v=a[0]===1?[3n,0n]:[1n,1n];
  else if(k<2)v=[1n,0n];
  else {
    let R=0n,B=0n;
    for(let d of new Set(a)){
      let m=a.filter(x=>x===d).length,g=a.filter(x=>x>d).length;
      let c=((1n<<BigInt(m))-1n)<<BigInt(g);
      let b=a.slice();b[a.indexOf(d)]--;
      b=b.filter(Boolean).sort((x,y)=>y-x);
      let [r,u]=RB(b);R+=c*r*r;B+=c*r*u
    }
    v=[R&mask,B&mask]
  }
  memo.set(key,v);return v
}
function inverse(r){
  let x=1n;for(let i=0;i<7;i++)x=x*(2n-r*x)&mask
  return x
}
for(let k=2;k<=42;k++){
  let a=[...parts(k)],ps=a.map(p=>{let [r,u]=RB(p);return u*inverse(r)&mask});
  let lo=0,hi=96;
  while(lo<hi){
    let w=(lo+hi)>>1;
    if(new Set(ps.map(x=>x&((1n<<BigInt(w))-1n))).size===a.length)hi=w;
    else lo=w+1
  }
  if(lo>=96)throw Error("not separated");
  console.log(k,a.length,lo)
}
```

Archive connections: [March k-periodicity across graphs, tournaments and primes](https://github.com/eliottcassidy2000/math/commit/38239e22efdff2236c21cb8fabf3fbce701ae55a) motivates counting a pointed path rather than only subgroup type; [contextual module invisibility and valuation interfaces](https://github.com/eliottcassidy2000/math/commit/c3ccc8b806e79344480d7a2142a0d55157e321cd) suggests testing the earliest visible binary bit; [October deep partition-function spectrum](https://github.com/eliottcassidy2000/math/commit/28a8e9691c478b94510f88d8433c4e6e65bc0637) suggests classifying partition types by a compressed arithmetic packet rather than expanding their ambient objects.

The underlying population remains abstract signed-extinction coset trees, not actual prime gaps.
