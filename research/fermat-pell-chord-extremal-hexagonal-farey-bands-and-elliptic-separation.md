# The Pell chord is the extremal hexagonal Farey square-sum edge

December 18, 2026. This connects [Cauchy's quartic norm-pair test](https://github.com/eliottcassidy2000/math/blob/dbb4448e679c66160c557e70c3455cbb6e18b4a3/research/cauchy-first-25-hexagonal-farey-square-sum-quartic-test.md), [Littlewood's chorded octant, Pell poset and 144 drop](https://github.com/eliottcassidy2000/math/blob/d928023fbfe7e53a33c2b85615c899f39cd79278/research/littlewood-pell-octant-chord-young-cap-chan-pak-144.md), and [Heraclitus's gcd-limit law](https://github.com/eliottcassidy2000/math/blob/195ca804eb00ef9c769931b6907f80a21ad43132/research/heraclitus-chord-square-sum-gcd-limit-law.md). The equalities below describe marked integer constructions, not bounds in the unrestricted Gauss circle problem, Chan–Pak, or Collatz.

## 1. A complete geometric parameter for the balance bands

Use hexagonal norm Q(a,b)=a²+ab+b². Let v,w form a determinant-one basis up to sign, A=Q(v), B=Q(w) with A≤B and A+B=k². The doubled cross Gram entry c satisfies 4AB−c²=3. Change the sign of w if needed so c>0. Let d=Q(v−w)=k²−c. The two poles ±w matter: use the shorter of the two differences. The parameter d is a positive odd integer, strictly smaller than k².

By the mod-8 obstruction in Cauchy's quartic test k is even, k=2u. Since Q(x,y)=(x−y)² mod 3, if 3|d the two differences of coordinates of v,w agree mod 3. If both vanish their determinant vanishes mod 3, impossible. Thus A=B=1 mod 3, and their sum could not be square. Hence d≡1 mod 6. The two first allowed bands are literally d=1 and d=7, not d=3 or 5.

Write t=(B−A)/2. Rearranging the Gram determinant gives

    t² = 2d u² − (d²+3)/4,    A=2u²−t, B=2u²+t.       (1)

Conversely any integral u,t≥0 with d odd positive and d<4u² satisfying (1) yields positive A,B and the positive Gram matrix [2A,4u²−d;4u²−d,2B] of determinant 3. The integer lattice-reduction argument in Cauchy's note realizes this as a determinant-one basis in the hexagonal lattice. Thus it is an all-height exact criterion for that marked band. At fixed k, |A−B| increases with d because 2dk²−d²−3 is strictly increasing for d<k². If a primitive basis has a square sum and no d=1 representative, its imbalance is at least sqrt(14k²−52) interpreted in the original variables: specifically |A−B|² ≥ 14k²−52. Equality is exactly d=7. For any prime dividing both A and B, primitiveness makes the norms odd and (1) forces that prime squared to divide (d²+3)/4. In particular the d=1 and d=7 bands are entirely coprime, consistent with but sharper than the general gcd-distribution observation on these restricted families.

## 2. The most balanced band equals the entire octant Pell ladder

At d=1, equation (1) is t²−2u²=−1. The unit difference v−w has hexagonal norm 1; rotate it to (1,0) and the determinant condition forces the two endpoints to be neighboring integer rays (t−1,1),(t,1) after allowed symmetries. Their norms are t²−t+1 and t²+t+1.

Every positive solution is t+u√2=(1+√2)(3+2√2)^(j−1), j≥1. Multiplication by (1+√2) identifies it bijectively with the positive Pell chord:

    R=t+2u, S=t+u;    R²−2S²=1,
    t=2S−R, u=R−S,
    A+B=4(R−S)², B−A=2(2S−R).

The actual square-sum edge determines R,S and hence the chord joining (R,0),(S,S), its primitive gcd and its exact cap C=(N−4RS−5)/8. It is not just identifying two equal counts. The same recovered coordinates determine Littlewood's width-two poset ratio R/S, its ordinal-sum extension counts RS and S², and the two signed shortcut rails

    4S²+1 → 6S²+2 → 3S²+1,
    4S²−1 → 6S²−2 → 3S²−1,

both dropping by S² in two steps. S is even, so their terminal sites are odd. At the first three rungs:

| j | chord (R,S) | (t,u) | (A,B) | drop S² |
|---:|---|---|---|---:|
|1|(3,2)|(1,1)|(1,3)|4|
|2|(17,12)|(7,5)|(43,57)|144|
|3|(99,70)|(41,29)|(1641,1723)|4900|

The middle row proves that Cauchy's first nontrivial norm-cap edge 43–57 and Littlewood's 17–12 chord / 144 drop are the same integral unit state. The separate first new square-total edge 3–61 is not in this band. At the middle row N=901, C=10. The 1/8 Gauss discrepancy relation uses the actual cap, not the Farey norm count.

The shared phase is as important as the equality. The (R,S) recurrence modulo 12 has period 4, with S=0 precisely at even j. Modulo120 it has period12, with S=0 precisely at j≡0 mod12. Thus 144 divides S² iff j is even; 1440 divides S² iff j is a multiple of 12. The 1440 **twisted** edge mark at j=2 is different (and was already studied in the [Pell frieze](https://github.com/eliottcassidy2000/math/blob/3b4fb21f6583bc5e8b6de895555f10c8f6b79d0f/research/littlewood-collatz-pell-frieze-144-and-1440-signed-marks.md)). Mod9 S=0 at j≡0,6 mod12, while mod7 S=0 at j≡0 mod3. Therefore no Pell chord simultaneously has 9|S and 7∤S. This is a small, exact analogue of [the 146-halving common ternary unit phase](https://github.com/eliottcassidy2000/math/blob/041002b7592c75a82eed51fac0e345edf0238c43/research/littlewood-collatz-146-four-ideal-targets-shared-ternary-clock.md); it is NOT a test of the actual large 146 ideal targets.

## 3. The second admissible band has its own two Pell orbits

At d=7, y²−14u²=−13. Multiply by powers of ε=15+4√14. For a positive norm-negative element α=y+u√14>0, reduce to [sqrt(13/ε),sqrt(13ε)). Then u=(α+13/α)/(2√14)<3, leaving only u=1,2. The latter would require y²=43. The two reduced seeds are ±1+√14; multiplying by positive powers of ε yields all solutions with u>1 and y>0, up to sign/conjugation. The initial u=1 fails d<k². The next two solutions are (u,y)=(11,41),(19,71), producing the actual pairs (201,283) at k=22 and (651,793) at k=38. These are exactly the nearest possible band after d=1.

## 4. Can both bands occupy the same square total?

If one k>2 supports both, then t²−2u²=−1 and y²−14u²=−13. Starting with the positive d=1 Pell index j, the second condition requires 14u_j²−13 to be square at every prime. This supplies a *same-index* modular wheel, not independent local choices. Exact replay below uses 158 primes, all ≤5000. The common modulus is 2963211799833445984218678060907470566040816000, and exactly 16384 index classes remain. The smallest positive survivor greater than one is

    34619964681237560485106762313071718444000.

This gives a rigorous bounded exclusion for every 2≤j<that integer. No large Pell integers need to be materialized. Neither local tests nor the wheel alone exclude every integer j.

There is also a clean all-height algebraic reduction: put x=28u²−13, Y=28uty. Then

    Y²=(x−1)(x−13)(x+13)=x³−x²−169x+169.

This is the minimal elliptic curve Cremona 17472n2, rank one and torsion order four, as identified by the [Cremona table and generator record](https://github.com/JohnCremona/ecdata/blob/6fedd3ab463a70e52061ebc0b04832ad19fd2e01/allgens/allgens.10000-19999#L50465). The [published integral-point list](https://github.com/JohnCremona/ecdata/blob/6fedd3ab463a70e52061ebc0b04832ad19fd2e01/intpts/intpts.10000-19999#L50465) gives x=−13,−11,0,1,13,15,169. Its largest x is 169, and the only x=28u²−13 with positive integral u in that set is 15 at u=1. Hence **the published integral-point data imply no common square total k>2**, a complete answer conditional only on completeness of that finite table. The table's [method documentation](https://johncremona.github.io/ecdata/) says its lists were compared with Magma and are hoped complete; independent proof-mode recomputation is still needed before claiming a standalone unconditional all-height proof. Local Sage was unavailable and the public SageCell/Magma requests failed. A reproducible Sage verification target is

```python
E = EllipticCurve([0,-1,0,-169,169])
assert E.rank(proof=True) == 1
print(E.gens(proof=True))
assert set(ZZ(P[0]) for P in E.integral_points(both_signs=True)) == {-13,-11,0,1,13,15,169}
```

No claim is made that this settles the 146 Collatz ideal problem, or any convergence target. It closes the finite modular bracket and isolates a much smaller, ordinary elliptic computation for an independent all-height check.

## 5. Exact modular replay

```js
const base=[269,229,11,31,1153,37,1217,179,197,43,131,433,191,271,109,457,643,659,991,17,1321,1187,827,1151,227,881,89,353,53,73,107,683,19,29,59,241,47,761,1009,5,23,601,379,199,41], steps=[[1801],[487],[97],[193],[257],[1291,103,509],[139,71],[3499],[1471,587],[4003,79],[2027,1013],[3467,1733],[811,173,233],[1693,727,1451,3631],[619,61,311,557,1301,1303],[1483,211,317,743,1697,1907],[2543,163,491,1229,1231],[773,431,859,1033,1117,1721],[1109,223,443,593,739,1999],[1063,1061,1889,2477,2833,3067],[4463,1163,1553,2909,3881],[1579,157,947,1423,2053,2843,3319],[3217,1609,1741,2411,4019,4289,4421],[1223,563,1129,1597,1973],[3637,857,1069,1283,3851,4493],[971],[4373],[977,367,853,1831,2441,3659],[283,569,709,1277,1279,1847,2273],[2137,2671,3203,4093,4273],[2663],[769]];
function table(p){
 for(let t=2;t*t<=p;t++)if(p%t===0)throw Error("nonprime");
 let s=new Uint8Array(p);for(let i=0;i<p;i++)s[i*i%p]=1;
 let a=1,b=1,g=[];
 do {
  g.push(s[((14*b*b-13)%p+p)%p]);
  [a,b]=[(3*a+4*b)%p,(2*a+3*b)%p];
 }while(a!==1||b!==1);
 let q=g.length,arr=new Uint8Array(q);
 for(let i=0;i<q;i++)arr[(i+1)%q]=g[i];
 return {q,arr};
}
let M=1n,R=[0n];
const gcd=(a,b)=>b?gcd(b,a%b):a;
function incorporate(p){
 let {q,arr}=table(p),f=q/gcd(q,Number(M%BigInt(q))),NR=[];
 for(let i=0;i<f;i++)for(let r of R){
  let x=r+M*BigInt(i);
  if(arr[Number(x%BigInt(q))])NR.push(x);
 }
 R=NR;M*=BigInt(f);
}
for(let p of base)incorporate(p);
if(M!==5191560n||R.map(String).join(",")!=="0,1,2595780,2595781")throw Error("base");
for(let step of steps)for(let p of step)incorporate(p);
let next=R.filter(x=>x>1n).reduce((a,b)=>a<b?a:b,M);
if(M!==2963211799833445984218678060907470566040816000n||R.length!==16384||next!==34619964681237560485106762313071718444000n)throw Error("wheel");
```

## 6. Fresh historical links

- [June triangular tower](https://github.com/eliottcassidy2000/math/commit/20094eb01acb95dc9230c5169dcb72a99d7b9a6b): the raw interval 21,22,23,24 is the unique shared block of the additive/square towers; the softer shared-endpoint overlaps instead form Pell families. This is the direct analogue of distinguishing an identical marked object from a collision of values.
- [March 146-word tournament language experiment](https://github.com/eliottcassidy2000/math/commit/24a9a1c47a2163ccb413ef524da63bae52d30d94): a small bigram/trigram comparison prototype trained on a 146-word vocabulary. This is a separate observed count, not evidence for exponent 146.
- [March rank-two perturbation](https://github.com/eliottcassidy2000/math/commit/c87af8eb9edbf500d49dab26b214aacd61a52b62): the 57 checked H=171 regular seven-vertex tilings had a signed-adjacency rank-two perturbation of scalar 25I. The two special eigenvalues were 23±sqrt(10). It demonstrates another setting where a particular marked direction, rather than an unmarked total, carries the difference.

Next: independently certify the elliptic computation, and apply the band parameter d=Q(v−w) to other shell families. The same-index constraint, not separately compatible moduli, is the reusable obstruction.
