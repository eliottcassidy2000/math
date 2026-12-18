# The first eight-slot sign balance needs exactly ten axes: a Walsh certificate

The cubic-swap construction gave [13 axes for eight slots](https://github.com/eliottcassidy2000/math/blob/0928d567e712174fb458e1e7becdfecb64b82df4/research/pollock-first-sign-balance-cubic-swap-compression.md). The unrestricted answer on a one-magnitude unit sign cube is **10**, even insisting on a unique first zero multiset. An eight-slot example in ten axes also follows from the classical switching-function examples cited by [Freixas–Freixas–Kurz, §2.1](https://epub.uni-bayreuth.de/id/eprint/2766/1/Characterization_Threshold_Functions.pdf). The Walsh certificate below exhibits the unique witness directly and keeps the marked integral quotient.

## Explicit ten-row board

Label the eight desired slots by the binary words t=0,…,7. The seven nonconstant Walsh rows are w_s(t)=(-1)^(s·t), for s=1,…,7 in binary dot-product notation. Add these three balanced sign rows, specified by their Walsh expansions:

- (w_1+w_2+w_4−w_7)/2;
- (w_2+w_3+w_4−w_5)/2;
- (w_1+w_3+w_4−w_6)/2.

For each expression the four indices sum to zero by XOR. The four character values therefore multiply to +1; reversing the displayed minus sign makes their product −1. Consequently their signed sum is always ±2, as required. As bitmasks of positive entries (bit t is slot t), all ten rows in displayed order are
`[85,51,153,15,165,195,105,23,27,29]`.

The seven Walsh rows already span the zero-mean hyperplane, so the matrix M has kernel exactly the constants. Let W=im M. For a point in W whose first seven coordinates are signs y_1,…,y_7, each of the last three coordinates is a sign precisely when the product of the corresponding four y's is +1. These three binary parity checks are independent: each uses its own private coordinate (7, 5 or 6). So only 2^(7−3)=16 cube vertices lie on W. They must be the eight columns and their negatives: the Walsh portion distinguishes all eight linear characters on nonzero s. The negative of one cannot be another, since a linear character is multiplicative on s,s′ and their sum for distinct nonzero s,s′. Hence all sixteen signed columns are distinct.

Choose a rational functional that vanishes on W but on no cube vertex outside it. Select all cube vertices on its positive side, and select precisely the eight columns on W. This takes one vertex from every antipodal pair. A zero sum uses only columns; since the kernel is the constants, their multiplicities must all agree. Thus the first zero uses eight slots and is unique as a multiset. The arithmetic statement is exact through eight slots for fixed nonzero magnitude in each of ten distinct primes greater than eight, because the first moment already forces all signed counts to be zero, and then so is the cube sum.

For the lower bound, the [reference-sign dictionary](https://github.com/eliottcassidy2000/math/blob/d17fbc5a5354d0a262a5f03d6f86db71452c1cbd/research/pollock-unit-sign-cube-threshold-dictionary-sharp-ten-factor-break.md) sends a four-safe d-axis antipodal bank to a Boolean function on d−1 variables with no two-for-two trade. The [classical threshold cutoff, §2.1](https://epub.uni-bayreuth.de/id/eprint/2766/1/Characterization_Threshold_Functions.pdf) says that through eight variables it must be threshold. Its strict affine separator homogenizes in the reference sign to a strict linear separator of the bank, precluding a zero at any length. This proves d≥10 in the unrestricted model.

## Power-of-two generalization

For n=2^k, k≥3, take the n−1 nonconstant Walsh rows. For any affine two-plane in the binary index space not containing zero, add its four-character sum with one sign reversed and divide by two. Each gives exactly one binary parity check. The common kernel of all these checks consists of affine Boolean functions on the punctured index space.

Indeed, if f passes the checks, for fixed nonzero a the value f(b)+f(a+b) in F_2 is constant over b outside {0,a}: two unequal pairs produce the avoiding-zero plane {b,a+b,c,a+c}. Therefore the defect f(a)+f(b)+f(a+b) depends only on a, and by symmetry it is constant over all distinct nonzero a,b. Define f(0) to be that constant. Subtract the constant to obtain a linear function on the entire space. Conversely affine functions pass all checks. One may thus retain a check basis of exactly n−k−2 planes. This yields **2n−k−3** axes for a unique first n-slot balance. The number is sharp for this Walsh-plus-plane-check tie-slice design, since each additional row supplies just one parity equation. The cubic graph remains better for many larger n.

## Integral replay at n=8

All ten rows lie in the lattice 2A + Zs, where A is the sum-zero lattice and s is any of the balanced rows. The gcd of their 7×7 minors after deleting the eighth column is 64. Since the index of 2A + Zs in A is also 64, this retains the complete quotient (Z/2)^6, exactly as the full 35-row bank. This preserves the lattice data in the [fixed-lift comparison](https://github.com/eliottcassidy2000/absolute-shtuka/blob/4c2bf57495d69061047fa050a1cdf3440cee4285/sources/balanced-cut-group-fixed-lift-obstruction.md), not the action on every individually chosen row. It is not an arithmetic Frobenius or positive-index Pollock result.

```python
from itertools import combinations
from math import gcd
masks = [85,51,153,15,165,195,105,23,27,29]
rows = [[1 if m>>j&1 else -1 for j in range(8)] for m in masks]
def det(a):
    if not a: return 1
    return sum((-1)**j*x*det([r[:j]+r[j+1:] for r in a[1:]])
               for j,x in enumerate(a[0]))
g = 0
for I in combinations(range(10),7):
    g = gcd(g, det([rows[i][:7] for i in I]))
assert g == 64
```
