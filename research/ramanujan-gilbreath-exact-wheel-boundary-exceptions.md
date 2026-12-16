# Three two-prime exceptions in the cap-18 shift screen

The [fixed-shift horizon](https://github.com/eliottcassidy2000/abstract-structures/blob/cebaa439a75831718ba8feb13332231ba7772cb0/abstract-concepts/gilbreath-first-missing-prime-and-exact-tail-horizon.md) reduces the local admissibility question to the least missing odd prime and a six-integer window. The exact head gives a sharper classification: **for least missing prime at least 5 the least missing odd prime alone determines the horizon except for possible corrections from 13, 19 and 31**, when the least missing prime is respectively 11, 17 and 29. The small pair 3,5 has one further exception. In the inverse problem of screening shifts for a given N≥12, **only N=15,21,33 need two extra tests** beyond the forced primorial. All other targets need at most one.

## Boundary intersections

Write half-offsets ja+D_j with D=(0,0,2,9,17,17,35,35,…). For p≥7 and a nonzero mod p, normalize by subtracting the first tail offset and dividing by a. The tail visits 0,1,2,… from index 6. Let B_i(p) be shifts for which the head already includes normalized residue −i. Then
```
B_i(p) = { a ≠ 0 mod p : (j−6+i)a = 35−D_j mod p for some 0≤j≤5 }.
```
Because there are only six head terms, saturation cannot occur before the tail. For a given a, put r equal to the length of its initial run of hits B₁,B₂,… . The first saturation index is p+5−r: the last missing tail position is p−1−r.

Over Q, B₁∩B₂={−35/4} and this ratio does not belong to B₃. A modular triple must therefore come from a cross determinant of unequal entries from B₁ and B₂, or from evaluating a B₃ equation on −35/4. B₁ and B₂ have no zero-coefficient equations with vanishing right side at p≥7. B₃ may, so keeping all of its equations in the determinant check matters. The finite candidate prime list is 7,11,13,17,19,23,29,31,37,71,97,107. Direct reduction gives every triple:
```
p          13  19  29  31  71  97  107
a mod p     1   1  18  18   9  64   18
```
The only quadruple is p=71, a=9; no quintuple exists. For p>107 the five B₁ residues are distinct and B₁∩B₂ is the single ratio −35/4. The resulting local horizons p+2,p+3,p+4 occur for 1,4,p−6 of the nonzero residues.

## Global and inverse use

A larger odd prime q cannot beat a smaller odd prime p's possible deadline p+5 if q≥p+6, since q's first saturation index is at least q+1. If q=p+4, its one exceptional quadruple can only tie. If q=p+2, it can strictly win only by consuming three or four residues in advance. The quadruple has q−2=69, not prime. Of the other triple primes only 13,19,31 have prime q−2. For each of these a strict win really occurs: choose a outside B₁ at p=q−2, choose its displayed exceptional residue at q, and impose divisibility by all smaller odd primes via CRT. For least missing prime 5, its greatest individual horizon is 8, while every prime ≥7 first saturates at index at least 10 (the explicit exceptions above obey that bound). The small pair 3,5 has one exception: a≡1 mod 3 and a≡4 mod 5 gives saturation at index 5 from prime 5 before prime 3 at index 6. For a≡2 mod 3, prime 3 saturates at index 4. All claims concern local residue coverage. 

For target N≥12 all odd primes ≤N−5 must divide a, since they saturate by their index p+5 otherwise. After this forced primorial, reject the corresponding intersections B₁∩…∩B_r at primes p=N−5+r for r=1,2,3,4. The r=1 and r=2 positions are consecutive, so at most one is an odd prime. The r=3 test is nonempty only at the seven displayed primes, and coincides with an ordinary test only at targets 15,21,33. The r=4 test occurs only at target 72, which has no other test. This gives an exact local wheel screen, not an occurrence or global Gilbreath theorem.

## Exact finite replay
```js
const D=[0,0,2,9,17,17];
function primes(n){n=Math.abs(n);const out=[];for(let p=2;p*p<=n;p++)if(n%p===0){out.push(p);while(n%p===0)n/=p;}if(n>1)out.push(n);return out;}
const exc=[...new Set(D.flatMap((d,j)=>D.flatMap((e,k)=>primes((35-d)*(k-4)-(35-e)*(j-5)))).concat(D.flatMap((d,j)=>primes(35*(j-3)+4*(35-d)))))].filter(p=>p>=7).sort((a,b)=>a-b);
if(exc.join()!=="7,11,13,17,19,23,29,31,37,71,97,107")throw Error("list");
const has=(p,i,a)=>D.some((d,j)=>((j-6+i)*a-(35-d))%p===0);
const xs=[3,4,5].map(k=>exc.flatMap(p=>Array.from({length:p-1},(_,i)=>i+1)
  .filter(a=>Array.from({length:k},(_,i)=>i+1).every(i=>has(p,i,a))).map(a=>[p,a])));
if(JSON.stringify(xs)!=="[[[13,1],[19,1],[29,18],[31,18],[71,9],[97,64],[107,18]],[[71,9]],[]]")throw Error("intersection");
const r=(i)=>D.flatMap((d,j)=>j-6+i?[[35-d,j-6+i]]:[]);
const q=r(1).filter(([a,b])=>r(2).some(([c,d])=>a*d===b*c));
if(q.length!==1||q[0][0]*4!==-35*q[0][1]||r(3).some(([a,b])=>4*a===-35*b))throw Error("rational");
```
