# 19 and 37 on one elliptic tower, with a Ferrers carry

This continues the [19/37 signed rails](prime_geometry_19_37_signed_rails_20261208.md), the [prime clock orientation test](prime_clock_orientation_19_37_20261208/README.md), the [7/21 elliptic curve](projective_caps_elliptic_trefoil_20261208.md), and the [C/A/B Ferrers stripes](ferrers_zeckendorf_stripe_lanes_20261203/README.md). The new bridge is between explicit endomorphisms and explicit registers. It does not identify an elliptic inverse tree with a Collatz orbit or a tournament path count.

## 1. The same curve contains both prime clocks, including the choice of lift

Take E: y²+omega y=x³+1 over F4, and retain the order-three map rho(x,y)=(omega²x,y). Its base Frobenius is pi=[2]rho, as proved in the cited 7/21 note. The relation rho²+rho+1=0 is exact. The norms
    N(3−2omega)=19,       N(4−3omega)=37
lead to actual polarized torsion branches, not just side-by-side modular identities:
    K19 = ker([3]−[2]rho) ⊂ E[19],
    K37 = ker([4]−[3]rho) ⊂ E[37].
Each kernel is one cyclic eigenline. On each full E[l] the two roots really occur: rho satisfies the split separable quadratic, and its determinant on torsion is one by the Weil pairing, which excludes a single primitive cube-root scalar on both axes. The conjugate eigenlines come from replacing rho by rho².

On K19, rho acts by 11=3/2, giving [3]=[2]rho, [6]=[4]rho, and [8]=−rho. On K37 it acts by 26=4/3, giving [3]=[4]rho^−1 and [6]=[8]rho^−1. This is precisely the difference between the (2,3,6) and (2,4,8) rail lists: at 19 the first two mixed entries share a direction layer, whereas at 37 all three mixed/dyadic signed layers agree in order after quotienting by rho. The negation mark is still separate. In the cyclic unit groups the orders are 18=2·9 and 36=4·9; mod 8 is not a quotient of either, and at 37 mod 2 forgets the arc sign. That is a multiplicative read, not the reciprocal-exponent identity 1/2+1/3+1/6=1.

Frobenius on the two 19-eigenlines acts by 3 and 14, each of order 18. On the two 37-eigenlines it acts by 15 and 20, each of order 36. Thus **the same elliptic curve first carries the fully rational 19-board at extension degree 18, and the 37-board at degree 36**, measured over F4; the first joint extension is degree 36. At these degrees rho^n=1 and pi^n is scalar [2^n]. The extra factor in degree 36 is not a ternary gain:
    2^18−1 = 3³·7·19·73,
    2^18+1 = 5·13·37·109.
Passing from 18 to 36 adds the 37 factor on the complementary sign side without adding any 3-adic depth. Higher 19 and 37 precision multiplies those first extension degrees by 19 or 37 for each new digit, since the corresponding valuations of 2^18−1 and 2^36−1 are exactly one.

## 2. One erased digit versus two, and the true 63/65 fork

From pi=[2]rho,
    E(F64)=E[7]≅C7²,
    E(F4096)=E[63]≅C63².
Indeed the extension degrees over F4 are 3 and 6, so the rational point condition is the kernel of [8−1] or [64−1]. This is different from the *cyclic* 7 and 21 over F4 and F16. More generally for r≥1 at extension degree 2·3^r, the exact 7-and-3 primary part is
    (Z/(7·3^(r+1)))²,
since v3(2^(2·3^r)−1)=r+1 and v7=1. Multiplication by three (or by 3/2) erases one digit on each coordinate: every element in the image has nine preimages until the 3-part is exhausted. In the Eisenstein description, 3 is a unit times (1−rho)², and the one-step ramified digit has size three, so the same loss can be read as **two successive ternary digits** in one ramified coordinate. The split at 19/37 is a different algebraic phenomenon from ramification at 3.

On the scalar cyclic chart Z/(7·3^s), the declared odd shortcut x↦(3x+1)/2 centers at x=−1, giving u↦3u/2. There is one erased ternary digit (three lifts per image) and the eventual sheet is the mod-7 coordinate. Its multiplier is 5, giving a fixed point and a six-cycle. On the two-coordinate elliptic sheet the corresponding recurrent space is F7², with one fixed point and eight six-cycles. For a fixed series of odd steps with varying halving exponents the affine offset may move the image cylinder, but the slope still has exactly one additional factor of three per odd step. None of these statements chooses a legal infinite parity history for an integer.

The quadratic twist over F4096 has Frobenius [−64] and hence point group **C65²**, where [3] is bijective. These are the lower and upper Hasse endpoints 63² and 65². The 61² count is impossible over that same field by the lower Hasse bound. Thus the neighboring 63 and 65 point budgets really separate a lossy branch and a reversible one; 61 is a different reading, not a third member of this elliptic pair.

The [actual Chan–Pak threshold](chanpak_63_group_actions_20261129/README.md) is compatible but logically separate: 7 and 21 are absent; 63 is attained, and directed-triangle joins give every later 7·3^j. The flanks 61 and 65 are attained too. Sevenfold symmetry starts at 189, and a single center with both physical scaled exits starts at **1701=63·27**, not at 63. The arithmetic multiplication has one chosen forward image per integer, the modular maps forget digits, and the tournament step needs actual endpoints to coincide. No completeness follows.

## 3. The Ferrers stripe provides two visible coordinates, but also a nontrivial carry

Use phi=(1+sqrt(5))/2 and the canonical Zeckendorf support S(n) in Fibonacci indices ≥2. Alongside the ordinary row length put the one-index-down reading
    L(n)=sum_(i in S(n)) F_(i−1) = floor((n+1)/phi).
This identity follows from F_(i−1)−F_i/phi=(−1)^i/phi^i. Summing over any finite nonconsecutive support bounds the error strictly between −phi^−2 and phi^−1 (compare the all-odd and all-even geometric sums). The integer in that interval is the displayed floor. Also the shift on value pairs is the invertible matrix (x,y)↦(x+y,x); unlike scalar multiplication by three it loses no digit modulo 3^s.

There is an exact finite observer theorem. For any modulus M, the integer Ferrers rows
    n ↦ (n mod M, L(n) mod M)
hit all M² pairs with limiting frequency 1/M². Moreover each pair has the **same conditional C/A/B stripe distribution**, and even the same conditional distribution of each finite stripe window. Fix n=a+Mk; the fractional part of (n+1)/(M phi) is an irrational rotation in k. The M equal intervals select L(n) mod M, and the fractional part theta={(n+1)/phi} is uniform inside each interval after rescaling. The stripe phase from the old note is {n/phi²}={phi^−1−theta}; any finite word is a fixed function of that phase. This realizes both finite residue registers with actual row addresses, without identifying their infinite joint dynamics with elliptic torsion. With a factor 2^j in M the initial Collatz j-bit parity word can be prescribed independently of the additional odd-modulus information.

The distinction becomes sharp under tripling:
    L(3n)=3L(n)+floor(3 theta−2/phi).
The possible carry values are **−2,−1,0,1**, all occurring. If the old Fibonacci pieces are tripled without recomputing the canonical support, the two linear readings scale together and reducing mod 3^s loses nine possibilities. Re-normalizing to the canonical Ferrers row introduces the actual carry above. Hence the genuine two-axis observer is not a conjugacy of scalar tripling with the elliptic nine-sheet map. The missing real phase is precisely what controls the readjustment.

## Exact replay (JavaScript)

```js
const check=b=>{if(!b)throw Error("failed")};
function order(a,p){let x=1,k=0;do{x=x*a%p;k++;}while(x!==1&&k<p);return k;}
for(let [p,rho,tor] of [[19,11,18],[19,7,18],[37,26,36],[37,10,36]]){
  check((rho*rho+rho+1)%p===0&&order(2*rho%p,p)===tor);
}
check(3**3-2**3===19&&4**3-3**3===37);
check(2**18-1===27*7*19*73&&2**18+1===5*13*37*109);
check((4**6+1)-128===63**2&&(4**6+1)+128===65**2&&61**2<63**2);
const phi=(1+Math.sqrt(5))/2;
let F=[0,1];while(F.at(-1)<50000)F.push(F.at(-1)+F.at(-2));
function down(n){let m=0;for(let i=F.length-1;i>=2;i--)if(F[i]<=n){n-=F[i];m+=F[i-1];}return m;}
let carries=new Set;
for(let n=0;n<=10000;n++){
  let m=down(n),a=n+1;
  check((2*m+a)**2<5*a*a&&5*a*a<(2*m+a+2)**2);
  let e=down(3*n)-3*m;
  carries.add(e);check(e===Math.floor(3*(a/phi-m)-2/phi));
}
check([...carries].sort((x,y)=>x-y).join()==="-2,-1,0,1");
```
