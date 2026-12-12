# The 55 seam in the 89 block leaves exactly 47: a Fibonacci/Lucas correlation law

The attached Zeckendorf triangle places a 55-block next to a 34-block inside 89. Keeping the **sign** of that lower block gives an exact two-scale law. In the infinite Fibonacci–Thue–Morse row, every Fibonacci displacement has the same autocorrelation **2/sqrt(5)−1**. At the matching *cyclic* Fibonacci block the limit is instead **five times that value**. At length 89 and shift 55 the cyclic numerator is exactly **−47**. This is the negative of the Lucas boundary fiber in [Hadamard's Zeckendorf/Gilbreath tape theorem](https://github.com/eliottcassidy2000/math/commit/9540d76d65bfd7727ad3d8932b9f03aa4c385df9), although the two statistics count different objects.

## A signed two-size transducer for the picture

Let F_0=0,F_1=1 and L_j=F_(j+2). Write W_j for the signs (−1)^s(n) of Zeckendorf digit sum s(n) on 0≤n<L_j. Unique greedy expansion gives
```
W_0=+,  W_1=+−,  W_j = W_(j−1) concatenated with −W_(j−2).
```
The second piece is exactly the interval beginning at L_(j−1); its leading chosen Fibonacci bit contributes the minus sign and forces the adjacent bit off. Equivalently use four marked letters A+,A−,B+,B−, with A_s -> A_s B_(−s) and B_s -> A_s. Project to the signs. The size type and sign are independent at the seam: distinguishing the two local split types and the leading sign requires all four states in this particular block refinement. This is a literal finite substitution, not a claim about the minimal machine for every possible encoding. For background see [the Zeckendorf parity sum-of-digits work](https://doi.org/10.1007/s12095-021-00507-w).

## Exact finite correlations

Write A_k(d) for the sum of W_k[i] W_k[i+d] over i<L_k−d. For d=L_j the immediate larger block has
```
A_(j+1)(L_j) = −L_(j−1): every crossing pair has opposite signs.
```
For k≥j+2 the head of its second block uses W_j. Define X_k as the inner product of the last L_j signs of W_(k−1) with W_j. The split identity is
```
A_k(L_j)=A_(k−1)(L_j)+A_(k−2)(L_j)−X_k,
X_(k+2)=−X_k.
```
The suffix is negated after two refinements, while the prefix is the same. Compute the first two boundary terms. X_(j+3)=−L_j since W_(j+2) ends in −W_j. To get X_(j+2), use the swap count B_i=<W_i, W_(i−2) W_(i−1)> for i≥2 (the word product here means concatenation). Opening W_(i−1) gives B_i=L_(i−2)−B_(i−1), with B_2=1, hence B_i=L_(i−3) for i≥2 if L_(-1)=1. For j≥3 the tail of W_(j+1) of length L_j is −W_(j−2) followed by −W_(j−1). Its inner product with W_j is X_(j+2)=−L_(j−2)+B_(j−1)=−L_(j−3). Thus A_(j+2)(L_j)=−L_(j−2).

Now close W_(j+1) as a circle and use shift L_j. Its two arcs of overlap have displacements L_j and L_(j−1). The total correlation numerator for j≥4 is
```
−L_(j−1)−L_(j−3) = −[F_(j+1)+F_(j−1)].
```
The two summands have a second exact reading: a cyclically legal j-bit Zeckendorf word beginning in 0 has F_(j+1) choices; beginning in 1 forces its two neighboring sites to be 0, leaving F_(j−1) choices. For j=8 the two counts are 34 and 13, giving 47 both here and on the XOR tape at eight steps (which compares bits eight apart). This does not say that the physical prime table is a Fibonacci parity tape.

## Infinite scale and the exact boundary factor

For the same fixed displacement use the boundary recurrence above. Let phi=(1+sqrt(5))/2. With initial A_j=0, A_(j+1)=−L_(j−1) and the two antiperiodic forcings, the Fibonacci convolution gives the limiting ratio
```
[−L_(j−1) + (L_(j−3)/phi+L_j/phi²)/(1+phi^(−2))] / phi^(j+2).
```
In Binet's formula the coefficient of (−1/phi)^j cancels exactly, and the remaining expression is (phi^(−2)−phi^(−1))/sqrt(5)=2/sqrt(5)−1. For the first three displacements 1,2,3 the same result follows using the short initial pairs (X_(j+2),X_(j+3))=(−1,−1),(0,−2),(−1,−3), respectively.

There is an exact version at **any fixed displacement d**. Choose the first s with L_s≥d, store A_s(d),A_(s+1)(d), and the two inner products X_(s+2),X_(s+3) computed against the length-d common prefix. Replace the preceding numerator by
```
A_(s+1)(d) + A_s(d)/phi − (X_(s+2)/phi+X_(s+3)/phi²)/(1+phi^(−2)).
```
Divide by phi^(s+2). Every signed Fibonacci block then differs from its limiting correlation times its length by O(d), uniformly once its size exceeds d. This follows by solving the inhomogeneous recurrence: its period-four forcing gives a bounded period-four particular solution of size O(d); subtract the growing Fibonacci mode and the remaining mode decays. For a shorter block the trivial bound is O(d). An arbitrary initial interval [0,N) splits greedily into O(log N) signed blocks; each boundary introduces at most d crossing pairs. Thus the error for the full interval is O(d log N), and the limit is not confined to exact Fibonacci endpoints.

In contrast, the moving finite cyclic window above has normalized correlation tending to −(phi^(−2)+phi^(−4))=2sqrt(5)−5, precisely five times the infinite-row value at any fixed Fibonacci displacement. At the image's 89 block it is −47/89. This is a finite seam law, not a contradiction: making the displacement macroscopic and closing the boundary changes the measured statistic. It gives a concrete counterpart to the Paley filtration story, where collapsing an entire shell does not preserve each marked shift.

## Binary square-matrix and machine interfaces

For a length-L block the square matrix K_(i,j)=W[(j−i) mod L] has row Gram entries equal to the cyclic correlations just computed. It can be drawn as a marked bipartite tournament comparison (row vertices against column vertices), with the two within-panel tournaments arbitrary. Alternatively any square binary matrix in a fixed chart splits into two triangular arc fillings and its diagonal; changing the order of the chart must carry that mark. The boundary dot product is the additional read required to multiply the two interval charts. For unrestricted words of length at least 2d, a block can answer arbitrary length-d left and right correlation seam tests iff it retains its first and last d signs: varying a single sign in the test block reads the corresponding coordinate. Thus the worst-case raw interface is exactly 2d bits, even though the four marked Fibonacci types generate these boundary words compactly.

In the binary Gilbreath sea, the parity difference machine is D=1+shift over F2, and D^(2^h)=1+shift^(2^h). In particular a comparison across eight sites is a genuine tape read rather than a putative carry-free rule for the full integer sequence. The historical [runner tournament clock](https://github.com/eliottcassidy2000/math/blob/54b0cd18e041a48eaa18c252986e9f89596552b9/00-navigation/SESSION-LOG.md) supplies the original experiment of binary window comparisons; [the literal Turing-machine certificate work](https://github.com/eliottcassidy2000/math/commit/7f6987db0cc31f79d603cfa58488a23d3e5c4b75) insists on preserving the actual readout state; [the invisible Gilbreath banks](https://github.com/eliottcassidy2000/math/commit/9cf88dccfc597f075696d33e8aee93bc20f38412) show why those finite reads cannot be promoted to a prime-distribution theorem. The [Zeckendorf/Ferrers packing](https://github.com/eliottcassidy2000/math/commit/28e4bd43508d3d4af01fad7938d0f8dcda1eedbb) and [curried seam](./curried_euler_zeckendorf_seam_20261209.md) supply the nested picture and the first boundary guard.
