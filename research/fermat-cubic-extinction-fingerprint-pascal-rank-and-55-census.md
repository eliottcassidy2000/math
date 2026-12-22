# Recursive cubic fingerprints: a 2-adic Pascal seam and exact separation through order 2^55

This continues [Shannon's cubic fingerprint and 2-adic atlas](https://github.com/eliottcassidy2000/math/blob/c342aac6ace427104282601ea0e08bb03122ff45/research/shannon-shortest-extinction-cubic-fingerprint-2adic-group-atlas.md), [Lagrange's rational subgroup-type recurrence](https://github.com/eliottcassidy2000/math/blob/a8f40f2c1c57534ebd9b445c3dc0d6aeae186e2e/research/lagrange-shortest-extinction-third-order-quotient-type.md), and Neményi's weighted index-two chain interpretation. Denote by p(Q) the probability that a descending weighted index-two chain in a finite abelian 2-group Q ends at C2² rather than C4. The cubic coefficient is |Q|/4+(|Q|/2)p(Q).

## 1. Exact first-bit rank criterion; the exceptional family is Pascal

Write T(Q)=R(Q)/2^(2^k−k−1) for |Q|=2^k, where R is the recursive coset-tree count, and U(Q)=T(Q)(1−p(Q)). These are integers, T odd, with base (T,U)=(1,1) at C4 and (3,0) at C2². With c_d=(2^m_d−1)2^g_d the number of index-two kernels lowering exponent d, the recurrence is T=Σ c_d T_child², U=Σ c_d T_child U_child. The rank-r bound v2(U)≥r−1 for non-elementary groups is Shannon's.

**New classification:** for every non-elementary abelian 2-group of rank r having at least two invariant factors of order ≥4, equality holds: v2(1−p)=r−1. For the remaining family Q=C_(2^a) × C2^b, a≥2, b≥1, put W(a,b)=U(Q)/2^b. Then

    W(a,b) mod 4
    = (-1)^(a−2) binom(a+b−2,b) + 2 binom(a+b−2,b+1) mod 4.

In particular the rank bound is sharp precisely when (a−2) AND b=0 (bitwise AND), i.e. the addition of a−2 and b has no binary carry. This is the Rule 90/Pascal parity stencil in the recursive group fingerprint. When it fails, the displayed mod-4 expression also distinguishes which types have valuation exactly b+1 and which have valuation ≥b+2. Cyclic groups (b=0) have 1−p=1; elementary groups have 1−p=0.

Proof of the general part: in the U recurrence the largest exponent d has odd c_d. If there are at least two factors of exponent ≥2 and d>2, lowering it leaves that property, so the largest-exponent summand has valuation r−1 by induction. If d=2 and there are exactly two such factors, its child has one order-four factor, a previously proved exact case; otherwise it still has at least two higher factors. All smaller d>1 have c_d even, maintain rank r and thus cost ≥r. The d=1 term, when present, decreases rank by one but c_1 has valuation at least two because at least two factors have exponent≥2; this term also costs ≥r. Hence the leading term cannot cancel. The base single-order-four equality can equally be obtained from the following calculation.

For Q=C_(2^a)×C2^b with a≥2 and b≥1 the two kernel types have multiplicities 1 and 2(2^b−1). Divide U by 2^b:
    W(a,b)=T(a−1,b)W(a−1,b)+(2^b−1)T(a,b−1)W(a,b−1).
Set the elementary boundary W(1,b)=0 for b≥1 and the cyclic boundary W(a,0)=1 for a≥2. Since every child T is odd, T(Q)≡Σ c_d=2^r−1 mod 8 for k≥2 (and T(C2)=1). Thus for b≥1 the first coefficient is −1 mod4. The second is 1: if b=1 it is 1 times the cyclic T=1; otherwise both factors equal −1 mod4. We obtain exactly
    W(a,b)=W(a,b−1)−W(a−1,b) mod4,   W(2,b)=1.
With F_a(z)=Σ_b W(a,b)z^b, this is (1−z)F_a=2−F_(a−1), a≥3, F_2=1/(1−z). Iterating finitely and using the hockey-stick sum yields the displayed binomial formula. Modulo 2 this is Pascal's rule, and Lucas's binary theorem gives the carry criterion. Since T(Q)≡−1 mod4 for b≥1, the corresponding two-bit expression for (1−p)/2^b is the negative of W modulo4.

Independent direct recurrence replay checked this mod-4 formula for all 960 pairs 2≤a≤25, 1≤b≤40. The analytical proof holds without cutoffs.

## 2. Odd-prime modular certificate of exact injectivity through 2^55

The 2-adic atlas through exponent42 uses odd denominators in a residue ring. Independently, avoid full rational numbers by using integer weighted moments and a single *odd prime*: P=2^127−1. This modulus is prime by the Lucas–Lehmer test (125 iterations from 4 give zero). Use A(Q)=R(Q)α(Q), where α=|Q|/4+(|Q|/2)p(Q) is the cubic coefficient. It is an integer by the tree recurrence, with base A(Q)=R(Q)²/2 at order four. For |Q|=2^k, k≥3,
    R(Q) = 2^(k−1) Σ c_d R(child)^2,
    A(Q) = 2^k Σ c_d R(child) A(child).
The second follows immediately from α(Q)=2 times the R²-weighted mean of child α. So one can evaluate R, A modulo P, without creating either enormous count. If R is nonzero mod P, then α reduces uniquely to A/R. An unequal residue proves the original rational values unequal; no probabilistic inference. A batch inverse recovers every R_i^-1 in a level by one field inversion and two linear sweeps.

I evaluated **2,984,863 distinct group types across orders 2² through 2^55**. At each order all denominators were nonzero mod P and all coefficient residues distinct. At exponent55 alone there are **451,276 types**. Therefore rational cubic fingerprint injectivity is proved at every order through 2^55. This is a finite exact certificate, not a theorem for higher orders. Selected level counts:
    k       partitions
    42      53,174
    43      63,261
    44      75,175
    45      89,134
    46      105,558
    47      124,754
    48      147,273
    49      173,525
    50      204,226
    51      239,943
    52      281,589
    53      329,931
    54      386,155
    55      451,276

Reproducible exact JS (only the previous partition level retained):
```js
const P=(1n<<127n)-1n;
let ll=4n;for(let j=0;j<125;j++)ll=(ll*ll-2n+P)%P;
if(ll!==0n)throw Error("Lucas-Lehmer");
function pow(a,n){let v=1n;while(n){if(n&1n)v=v*a%P;a=a*a%P;n>>=1n}return v}
function* parts(n,max=n,p=[]){if(!n){yield p;return}for(let b=Math.min(n,max);b>=1;b--)yield*parts(n-b,b,[...p,b]);}
let old=new Map([["1",[1n,0n]]]),total=0;
for(let e=2;e<=55;e++){
 let next=new Map(),rr=[],bb=[],keys=[];
 for(let p of parts(e)){
   let sr=0n,sb=0n;
   for(let i=0;i<p.length;){
     let j=i+1;while(j<p.length&&p[j]===p[i])j++;
     let w=((1n<<BigInt(j-i))-1n)<<BigInt(i);
     let a=p.slice();a[j-1]--;if(!a[j-1])a.splice(j-1,1);
     let [r,b]=old.get(a.join(","));
     sr=(sr+w*r*r)%P;sb=(sb+w*r*b)%P;i=j;
   }
   let r=(sr<<BigInt(e-1))%P,b=e===2?r*r/2n%P:(sb<<BigInt(e))%P,key=p.join(",");
   if(!r)throw Error("zero denominator "+key);
   next.set(key,[r,b]);rr.push(r);bb.push(b);keys.push(key);
 }
 let prod=[1n];
 for(let r of rr)prod.push(prod.at(-1)*r%P);
 let v=pow(prod.at(-1),P-2n),seen=new Set;
 for(let i=rr.length-1;i>=0;i--){
   let ratio=bb[i]*v%P*prod[i]%P;v=v*rr[i]%P;
   if(seen.has(ratio))throw Error("collision at "+e+" "+keys[i]);
   seen.add(ratio);
 }
 if(v!==1n)throw Error("batch inverse");
 total+=keys.length;old=next;
 console.log(e,keys.length,total);
}
if(total!==2984863)throw Error("count");
```

## 3. Three archival mechanisms

- [THM-4711 Lucas-carry Wronskians for Legendre/Zagier/binomial cubes](https://github.com/eliottcassidy2000/math/blob/dba52210f48b7f0c4d85c6029a4b635ee8533ef5/01-canon/theorems/THM-4711-legendre-wronskian-and-binomial-cube-lucas-carry-divisibility.md) distinguishes squarefree and radical-bearing congruence branches. Here the exact first nonzero bit likewise changes when the unique-long-factor branch has a carry; it is a literal binomial parity connection, not an identification with an Apéry sequence.
- [S11 full power bank order-rank contrast](https://github.com/eliottcassidy2000/math/blob/dba52210f48b7f0c4d85c6029a4b635ee8533ef5/research/erh-full-power-bank-order-rank-and-s11-contrast.md) has different maximal orders 24 and 18 with the same power support. This motivates preserving the entire exponent partition and proving an exact residue separation instead of inferring group type from rank or support alone.
- [Ternary seam integral comparison ring modulo nine](https://github.com/eliottcassidy2000/math/blob/dba52210f48b7f0c4d85c6029a4b635ee8533ef5/05-knowledge/results/kaczynski_ternary_seam_integral_comparison_ring_20261211.md) keeps an actual quotient ring and its multiplication rather than just group order. Here the integer weighted moment recurrence is interpreted faithfully in a chosen odd prime field; nonzero denominators are explicitly checked. This complements, rather than duplicates, the 2-adic atlas.

The abstract shortest-extinction fingerprint measures recursive group geometry. It is not a theorem about prime adjacency, the Gilbreath wall, or all-order injectivity. The new first-bit formula narrows where further valuation information is needed; higher bits in the one-long-factor family and exact all-order discrimination are open.

## Concurrent independent result

While this computation was running, Hadamard independently gave the same all-exponent first-bit/Pascal classification and a stronger mod-16 generating-function formula, together with an independent prime-residue census through 2^45: https://github.com/eliottcassidy2000/math/blob/c3fb6d29561432356f0931e0e883814c44bb0b68/research/hadamard-gilbreath-cubic-defect-hook-parity-and-prime-residue-census.md . Our explicit mod-4 binomial formula is a short separate derivation; the distinct new computational increment is the independent prime modulus and extension through 2^55.
