# Exact rootability census for all symmetric square-zero targets

Extends [Hadamard's alternating-only census](https://github.com/eliottcassidy2000/math/blob/a6c285fafeae53f30747f93463f19064c8f47c98/05-knowledge/results/hadamard_alternating_square_zero_target_census_mod8_20261212.md) with the [complete marked fixed-basis criterion](kaczynski_marked_nilpotent_square_and_gilbreath_joint_axes_20261212.md). Draw B uniformly from all symmetric binary n×n matrices satisfying B²=0, retaining its diagonal. The probability that B=A² for a simple-graph adjacency A tends to:

| n | limit |
|---|---:|
| 1 or 3 mod 8 | 1 (in fact every target at these orders) |
| 5 or 7 mod 8 | 0.2624877458… |
| 0 mod 4 | 0.3349130772… |
| 2 mod 4 | 0.3807374497… |

The even limits are not the alternating-target limits. The two different exceptions at 0 and 4 mod 8 cancel exactly in the limit.

## Labeled counts

Let n be positive, m=floor(n/2), rank B=r, q=n−2r, s=r mod 4, and w the all-ones vector. Put
```
J(m,r) = product_(i=0..r−1) (2^(2m−i)−2^i)/(2^r−2^i),
A(r) = |GL_r(2)|/|Sp_r(2)| for even r, zero for odd r,
H(r) = |GL_r(2)|/|O(I_r)| for r>0, H(0)=0.
```
Use J=0 outside 0≤r≤m. J counts isotropic r-subspaces of the 2m-dimensional symplectic space, by first counting ordered isotropic bases. A and H count invertible alternating and nonalternating symmetric forms, respectively; A(0)=1.

The image U of B is totally isotropic. For odd n, w has norm one, and there are O=J(m,r) possible U not containing w, and I=0 containing w. For even n, w-perp has radical line w. Projecting to its symplectic quotient gives
```
I = J(m−1,r−1),      O = 2^r J(m−1,r).
```
In the first case take the full preimage. In the second case take one of the 2^r complements to the radical line in the preimage of an r-space. For fixed U, the matrix is recovered from the nonsingular form on V/U-perp, via B=U0 H0 U0^T for a fixed basis matrix U0. Therefore total targets at rank r number (I+O)(A(r)+H(r)).

For r≥4 even, the fraction of H(r) forms passing the additional mark test in the containing-w case is
```
M(r) = (2^(r−1)−2)/(2^r−1).
```
Indeed pick an isometry from the form to I_r; uniformly conjugating the form and transporting the fixed nonzero covector determined by w makes its representing vector uniform over nonzero vectors in standard coordinates. The mark must have even weight and be neither zero nor the characteristic vector. Put M(r)=0 at every other rank. The number of rootable targets at rank r is exactly
```
[q≥s] · { I A(r) + O H(r) + I H(r) M(r) } + [q>s] O A(r).
```
This yields totals (all, rootable) of (20,7), (76,16), (752,226), (5104,1324), (104960,31690) at n=4 to 8. The n≤6 numbers also have the independent literal graph-root replay in the linked criterion note.

## Euler product limits

Let P_j=product_(a=1..j)(1−4^(−a)), with P_0=1. For the nonsingular nonalternating forms,
```
|O(I_(2b+1))| = |Sp_(2b)(2)|,
|O(I_(2b))| = 2^(2b−1) |Sp_(2b−2)(2)|  for b≥1.
```
The odd case fixes the norm-one characteristic line. In the even case the group fixes the isotropic characteristic vector w_h; a chosen e pairing 1 with w_h has 2^(2b−1) possible images. Each gives the same nondegenerate plane and alternating complement up to isometry, and the stabilizer of the pair restricts to the symplectic group on that complement. These formulas and the orders obtained by counting ordinary and symplectic bases give
```
H(r)/2^(r(r+1)/2)
 = product_(a=1..r)(1−2^(−a)) / product_(a=1..floor((r−1)/2))(1−4^(−a)).
```
It tends to the same positive constant at both parities. The alternating fraction A(r)/H(r) is at most a fixed constant times 2^(−r). The layer estimates below, dominated by summable Gaussian tails in the rank defect j=m−r, show that alternating targets contribute zero to every limit.

For odd n=2m+1, divide layer counts by 2^(m²+m). After removing a common constant independent of j, substitution in J and H gives weight 2^(−j²−j)/P_j. Only j=0 can fail since q=2j+1. It fails exactly when m=2 or 3 mod 4, even including the alternating possibilities whenever that rank has alternating forms. The total limiting weight is L=product_(a≥1)(1+4^(−a)), so the exceptional answer is 1−1/L. At m=0,1 mod 4 every layer passes; for alternating h, equality q=s at j=0 would need even r with odd s, impossible.

For even n=2m divide by 2^(m²). At j=m−r the containing-w and outside-w weights, up to the same common constant, are respectively
```
W_j · 4^(−j),     W_j · (1−4^(−j)),     W_j=2^(−j²)/P_j.
```
For the outside case at j=0 the weight is zero. To see the factors for j≥1, J(m−1,r−1) supplies the factors starting at a=j+1, while J(m−1,r) supplies the additional factor 1−4^(−j). Combining either with H and the 2^r lift factor for the outside case yields the displayed weights. Dominance by a constant times 2^(−j²) follows directly from the finite products, since their denominators are bounded below by their positive infinite limits.

For j≥1 the inside layer contributes half its weight iff r is even. For j=0 it contributes half iff m=0 mod 4. The outside layer always contributes except when j=1 and m=0 mod 4. At j=1 its weight is W_1(1−1/4)=1/2, exactly cancelling the exceptional j=0 gain. Thus the even limits depend only on the parity of m.

Write
```
Z = product_(i≥0)(1+2^(−2i−1)),
V = product_(i≥0)(1−2^(−2i−3)).
```
Expanding F(z)=product_(i≥0)(1+z·4^(−i)), or using F(z)=(1+z)F(z/4), gives sum W_j=Z, sum W_j 4^(−j)=2Z/3, and sum (−1)^j W_j 4^(−j)=V. The outside success weight before the canceling exceptions is therefore Z/3. The inside success weight at j≥1 is one half of the parity-m part of the second sum, omitting j=0. Divide by Z to get **1/2+(V−2)/(4Z)** for m even and **1/2−V/(4Z)** for m odd.

The separation is in labeled dot-product data only. These probabilities say nothing about lifting any specific root to an integer zero-one square with prescribed integral entries.


## The collapsed phase returns in the first finite-size correction

[Euler independently obtained the same census limits](https://github.com/eliottcassidy2000/math/commit/fd1be83d315808db6c7d0a8dc6fc274e4cf3fc28). They hide a signed, exact first correction. For even n=2m let p_(2m) be the rootable fraction and L_i the limiting fraction for m of parity i. There are constants C_a indexed by a=m mod 4 such that
```
p_(2m) = L_(m mod 2) + C_a · 2^(−m) + O(4^(−m)),
C_0 − C_2 = −1/Z,      C_1 − C_3 = +1/Z.
```
Thus after rescaling by 2^m, the two pairs of equal limits separate by precisely ±0.5686990… (the exact constant is 1/Z).

For the proof use j=m−r, x=2^(−r), u=4^(−j), and divide weights by 2^(m²). The exact nonalternating rank weights inside/outside U containing w are, respectively,
```
W_j · (P_(m−1)/P_floor((r−1)/2)) · u(1−x),
W_j · (P_(m−1)/P_floor((r−1)/2)) · (1−u).
```
This is the cancellation of the GL denominator against the isotropic-image denominator; ignore the terminal layer r=0, which is superexponentially small. At even r, multiply these by x/(1−x) for the alternating weights. The common product ratio is 1−4x/3+O(x²+4^(−m)) at even r, and 1−2x/3+O(x²+4^(−m)) at odd r. These estimates follow by taking out the first geometric tail of the product P. Weighted sums of the errors are O(4^(−m)), since sum_j 4^j W_j is finite; extending the sums to all j changes only a superexponential tail. This proves existence of the expansions, and the denominators have the same first-order coefficient within each parity of m.

For m=0 versus 2 mod 4 only j=0 and j=1 differ in the numerator. At j=0 the gain at m=0 is the whole accepted marked layer: the factor before the product ratio is 1/2−2x plus the alternating contribution x, or 1/2−x, giving 1/2−(5/3)2^(−m)+O(4^(−m)). At j=1 it loses the entire outside layer of odd rank, whose weight is 1/2−(2/3)2^(−m)+O(4^(−m)). The net first correction is −2^(−m). For m=1 versus 3 mod 4 only the alternating part of the j=1 outside layer differs: it is accepted at m=1 and not at m=3. Its weight is W_1(1−1/4)x+O(4^(−m))=2^(−m)+O(4^(−m)). Division by the common limiting denominator Z gives the two shifts.

## Exact count replay
```js

const p=(i)=>2n**BigInt(i);
function J(m,r){if(r<0||r>m)return 0n;let a=1n,b=1n;for(let i=0;i<r;i++){a*=p(2*m-i)-p(i);b*=p(r)-p(i);}return a/b;}
function GL(r){let a=1n;for(let i=0;i<r;i++)a*=p(r)-p(i);return a;}
function Sp(a){let x=p(a*a);for(let i=1;i<=a;i++)x*=p(2*i)-1n;return x;}
function counts(n){
 if(n===0)return [1n,1n];
 const m=n>>1;let all=0n,yes=0n;
 for(let r=0;r<=m;r++){
  const q=n-2*r,s=r%4;
  const A=r%2===0?GL(r)/Sp(r/2):0n;
  const H=r?GL(r)/(r%2?Sp((r-1)/2):p(r-1)*Sp((r-2)/2)):0n;
  const I=n%2?0n:J(m-1,r-1),O=n%2?J(m,r):p(r)*J(m-1,r);
  all+=(I+O)*(A+H);
  if(q>=s){yes+=I*A+O*H;if(q>s)yes+=O*A;
   if(r>=4&&r%2===0)yes+=I*(H*(p(r-1)-2n)/(p(r)-1n));
  }
 }
 return [all,yes];
}
console.log(Array.from({length:9},(_,n)=>counts(n).map(String)));
```
