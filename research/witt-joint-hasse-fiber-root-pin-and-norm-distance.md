# Joint Hasse fibers: exact named root pins and a norm-code distance

Hadamard's [single-order digit code](https://github.com/eliottcassidy2000/math/blob/adea935d62f2b46be6d2388af8121c7dac598b0e/research/witt-unramified-first-lift-bottlenecks-frobenius-rs-code.md), [its higher-digit linearization](https://github.com/eliottcassidy2000/math/blob/9826e0289ac277089c2b7c9ba74b952a48c7c809/research/witt-unramified-higher-lift-digits-same-frobenius-code.md), and [Euler's joint coefficient register](https://github.com/eliottcassidy2000/math/blob/a29df8056af4c13bd47016416b6a6bd434e097df/research/witt-joint-frobenius-rs-derivative-register.md) describe which reported words occur. Here the target is different: **inside one prescribed joint report, how many actual root digits can be independently pinned, and how far apart can two indistinguishable lifts be?**

Let q=p^f. Fix lower root digits and vary the next digit of the monic normalized root polynomial by p^rA modulo p^(r+1) with deg A<q. Since the reduction of the polynomial is X^q−X, its derivative at each named residue is −1. Simple-root lifting gives actual next **root-digit differences A(x)** at the same residue labels x; no independent centering of marks. For any selected Hasse orders p^j in S, the differences of those reported digits are the evaluations of A^[p^j] by Hadamard's linearization (or take the polynomial Hasse register itself). Once the joint report is fixed and feasible, the free root-digit vectors form a translate of the evaluation code
```
C_S = eval { A : deg A<q and every occurring exponent has digit 0 at each j in S }.
```
This is Euler's kernel in actual root coordinates, rather than a dimension count on coefficient choices. The conclusion requires lower **root digits** fixed; knowing only lower reports does not suffice. No unstable identification with the absolute shtuka is used.

## Consecutive erased digit positions: exact repair radius and named pins

Multiplication of exponents by p modulo q−1 cyclically rotates their base-p digits. Using the same Frobenius permutation of all coordinates, move a cyclically consecutive set S of length r to the top r positions. The remaining root-digit code is the ordinary evaluation code of degree <h, h=q/p^r, on F_q. Therefore:

- Any b≤h named root digits can be pinned **while keeping any fixed feasible joint report**; the exact count of lifts is q^(h−b).
- The minimum distance between distinct compatible root-digit vectors is q−h+1.
- From arbitrary proposed root digits, the worst number of changes needed to meet the fixed report is exactly q−h. The upper bound matches any h coordinates by interpolation. For sharpness choose a feasible base word plus the evaluation of T^h in the rotated coordinates (when h<q). Its difference from any candidate has degree exactly h, so can agree at no more than h places.

For p=3,f=4 and derivative orders 3 and 9, h=9: any nine roots' next digits can be kept, 72 edits can always meet the specified report, and some requests genuinely need 72. This is a Hamming cost on the physical root lifts, not the number of reads used to determine a derivative output.

## Repeated digit blocks: the distance is exact, but the pin geometry changes

Here is a sharp contrasting family. Suppose f=g t, t≥2, and after a cyclic rotation the **unseen** digit positions consist of the first l positions of each length-g block, with 1≤l≤g. Put γ=p^l and L=(q−1)/(p^g−1). The maximal allowed exponent is (γ−1)L. A nonzero kernel codeword therefore has at most (γ−1)L zeros, and equality is attainable:
```
A(X) = ∏_(c in T) (X^L − c),     T ⊂ F_(p^g)^×, |T|=γ−1.
```
Each term X^(jL) with j<γ has identical allowed base-p digits in each block and no carry. The finite-field norm X^L has exactly L preimages of each nonzero c. Hence the distance is **q−(γ−1)L**, with all the zero locations of the witness being a union of explicit norm fibers. This contrasts with the consecutive kernel even when the dimensions agree.

In the quadratic case t=2, fix a nonzero norm value c. On its named fiber, X^(p^g)=c/X, so X^(a+p^g b) with 0≤a,b<γ reduces to c^b X^(a−b), and every Laurent power from 1−γ through γ−1 occurs. Multiplying by the unit X^(γ−1) gives all polynomials through degree 2γ−2. Thus for **any b named sites in the same nonzero norm fiber**, the pin rank is exactly min(b,2γ−1). In particular those sites cannot be treated as a generic RS observation bank of dimension γ².

At q=81, p=3, g=2, l=1, the unseen positions {0,2} correspond to views at 3 and 27. Both this kernel and the consecutive example have dimension nine. Here the exact distance is 61, not 73; the ten named sites of any nonzero norm fiber carry only five independent pin conditions. After subtracting the fixed joint baseline, all these conclusions apply equally to affine joint-report fibers. The view at 27 includes a fixed first-layer baseline; we are not claiming an all-zero raw report there.

### Sharp arbitrary-pin guarantee for periodic blocks

Write the allowed polynomials as functions of the t conjugates X,X^(p^g),...,X^(p^((t−1)g)), of separate degree ≤γ−1 in each. Any set of at most 1+t(γ−1) named roots admits arbitrary pins: to isolate one target label, allocate a distinct linear factor for each other label among the t conjugates, no more than γ−1 factors per conjugate. Each chosen conjugate separates distinct field elements, so the product vanishes at all other labels and not at the target. If p^g≥2+t(γ−1), the guarantee is exact: on the subfield F_(p^g) the conjugates agree, leaving only degree ≤t(γ−1), so one more pin on that line can fail. At q=81 this gives **five arbitrary pins, but not six**, alongside distance 61. By contrast, adjacent derivative orders with the same joint rank leave nine arbitrary pins and distance 73.

## Direct small-field check

Use F_9=F_3[i]/(i²−2) and F_81=F_9[z]/(z²−(1+i)); 1+i is a nonsquare in F_9 because its norm to F_3 is 2. Integer labels have base-3 or base-9 digits as appropriate.

```js
const a9=(a,b)=>(a%3+b%3)%3+3*((Math.floor(a/3)+Math.floor(b/3))%3);
function m9(a,b){let x=a%3,y=a/3|0,u=b%3,v=b/3|0;return (x*u+2*y*v)%3+3*((x*v+y*u)%3)}
const add=(a,b)=>a9(a%9,b%9)+9*a9(a/9|0,b/9|0);
function mul(a,b){let x=a%9,y=a/9|0,u=b%9,v=b/9|0;return a9(m9(x,u),m9(4,m9(y,v)))+9*a9(m9(x,v),m9(y,u));}
function pow(x,k){let a=1;for(;k;k>>=1){if(k&1)a=mul(a,x);x=mul(x,x);}return a;}
const neg=x=>add(x,x);
const F=Array.from({length:81},(_,x)=>x).filter(x=>pow(x,10)===1);
const zeros=Array.from({length:81},(_,x)=>x).filter(x=>mul(add(pow(x,10),neg(1)),add(pow(x,10),neg(2)))===0);
const J=[0,1,2,9,10,11,18,19,20],M=F.map(x=>J.map(j=>pow(x,j)));
let rank=0;for(let j=0;j<J.length;j++){let i=M.findIndex((r,i)=>i>=rank&&r[j]);if(i<0)continue;
 [M[i],M[rank]]=[M[rank],M[i]];
 let a=pow(M[rank][j],79);for(let k=rank+1;k<M.length;k++){
 let t=neg(mul(M[k][j],a));for(let l=j;l<J.length;l++)M[k][l]=add(M[k][l],mul(t,M[rank][l]));
 }rank++;
}
if(F.length!==10||zeros.length!==20||rank!==5)throw Error([F.length,zeros.length,rank]);
```

## Independent archive comparisons

- [Sparse cyclotomic norm clocks](https://github.com/eliottcassidy2000/math/commit/15c5eb7fd47a2b5a0483c90792ec5a6ace427ec3) study stable principal-unit ranks, a different norm mechanism. Here finite norm fibers exactly attain a distance bound and delimit named root pins.
- [Dual Petersen and affine-plane observers](https://github.com/eliottcassidy2000/math/commit/5e82507322d3cc74d64f70e03ab50f139e1f3b14) demonstrate that the same coarse dimension can hide a specific surviving direction. The nonconsecutive Hasse kernel shows an analogous discrepancy in full minimum distance.
- [Zeckendorf covariance ordering](https://github.com/eliottcassidy2000/math/commit/cf6c43b68110085654579579a91626a346f85d20) reads the order of digits from a full statistic, not just from how many digits are observed. Here the pattern of viewed exponent positions governs pin geometry even at fixed rank.
