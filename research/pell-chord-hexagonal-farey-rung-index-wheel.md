# A Pell-index wheel excludes more than three quarters of hexagonal overlaps

For the primitive snapped circle chords put R_j+S_j√2=(3+2√2)^j. The square total S_j² occurs as a hexagonal Farey norm sum exactly when S_j⁴−3 is a sum of two squares, by the [quartic criterion](./cauchy-first-25-hexagonal-farey-square-sum-quartic-test.md). The [two-thirds rung exclusion](https://github.com/eliottcassidy2000/abstract-structures/blob/6e7f5afded175ab1e798c5f5254aad02383de4bb/abstract-concepts/pell-hexagonal-farey-two-thirds-exclusion.md) leaves j≡±1 modulo 6. A finite wheel **on the rung index**, not on the size S_j, raises the excluded fraction to greater than **75.11%**. Rung 5 nevertheless succeeds, so the obstruction does not remove all nontrivial Pell chords.

## Exact periodic certificate

For each p below, 6M is a period of (R,S) modulo p. On either surviving class modulo 6 exactly two residues modulo 6M have S_j⁴≡3 mod p. Modulo p², the power at 6M has coordinates (1,p b) with b a unit. Advancing by a period consequently changes S_j by p b R_j mod p². At each marked root R_j is a unit: R_j=0 mod p would force S_j²=−1/2 and then 3=1/4, hence p=11, not in the new bank. The quartic derivative in S_j is a unit as well. Precisely one of p successive copies of each root class therefore continues to have valuation at least two. The other p−1 copies have valuation one and are excluded by p≡3 mod4.

| p | M | b | Four roots mod 6M in surviving classes |
|---:|---:|---:|:---|
| 131 | 22 | 122 | 23, 43, 89, 109 |
| 47 | 23 | 8 | 43, 49, 89, 95 |
| 71 | 35 | 32 | 7, 77, 133, 203 |
| 1031 | 103 | 232 | 95, 301, 317, 523 |
| 359 | 179 | 343 | 349, 367, 707, 725 |
| 887 | 443 | 693 | 103, 989, 1669, 2555 |
| 1103 | 551 | 684 | 979, 1225, 2081, 2327 |
| 1319 | 659 | 1185 | 301, 1619, 2335, 3653 |
| 1367 | 683 | 1016 | 715, 2017, 2081, 3383 |
| 1487 | 743 | 434 | 257, 1229, 3229, 4201 |
| 2543 | 1271 | 215 | 1085, 1457, 6169, 6541 |
| 2687 | 1343 | 1826 | 1471, 3901, 4157, 6587 |

Conditional on j=6h+1 or 6h−1, each prime eliminates a fraction 2(p−1)/(pM) of h. The moduli pM are pairwise coprime, so the **exact** excluded density for this finite bank including the initial 3 and 11 vetoes is
```
1 − (1/3) ∏_(table) [1−2(p−1)/(pM)] = 0.751115417605… .
```
This only bounds the successful-rung density from above. It does not say that roots outside the listed vetoes are sums of two squares.

## The first nontrivial surviving rung

The initial vetoes handle j=2,3,4. At j=5, S=2378, and
```
2378^4−3 = 898213·35601481
           = (303²+898²)(984²+5885²).
```
The two Gaussian products give norm pairs (36,001,5,618,883) and (334,153,5,320,731); either realizes the second successful Pell rung. Both factors are prime by trial division to their square roots, so the quartic count formula gives exactly these two pairs. This is a constructive overlap, not merely a modular survivor. The value 144 at rung 2 still has its exact Collatz and poset interpretations but no hexagonal Farey square total.

## Integer replay

```js
const rows=[[131,22,122,[23,43,89,109]],[47,23,8,[43,49,89,95]],[71,35,32,[7,77,133,203]],[1031,103,232,[95,301,317,523]],[359,179,343,[349,367,707,725]],[887,443,693,[103,989,1669,2555]],[1103,551,684,[979,1225,2081,2327]],[1319,659,1185,[301,1619,2335,3653]],[1367,683,1016,[715,2017,2081,3383]],[1487,743,434,[257,1229,3229,4201]],[2543,1271,215,[1085,1457,6169,6541]],[2687,1343,1826,[1471,3901,4157,6587]]];
function G(a,b){return b?G(b,a%b):a;}
for(const [p,M,b,w] of rows){
 for(let d=2;d*d<=p;d++)if(p%d===0)throw Error("prime");
 let x=1,y=0,F=[],m=p*p;
 for(let j=0;j<6*M;j++){
  let z=(y%p)**2%p;
  if(j%2&&j%3&&z*z%p===3)F.push(j);
  [x,y]=[(3*x+4*y)%m,(2*x+3*y)%m];
 }
 if(x!==1||y!==p*b||F.join()!==w.join()||w.filter(j=>j%6===1).length!==2)
  throw Error(p);
 for(const [q,N] of rows)if(p!==q&&G(p*M,q*N)!==1)throw Error("CRT");
}
let num=1n,den=3n;
for(const [p,M] of rows){num*=BigInt(p*M-2*(p-1));den*=BigInt(p*M);}
if((den-num)*10000n<=7511n*den)throw Error("density");
for(const p of [898213,35601481])
 for(let d=2;d*d<=p;d++)if(p%d===0)throw Error("factor");
if(2378n**4n-3n!==898213n*35601481n)throw Error("factorization");
```
