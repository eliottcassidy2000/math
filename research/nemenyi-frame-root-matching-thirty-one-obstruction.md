# Improved Hall obstruction at 31 local edge losses

The [frame-root resilience bracket](nemenyi-frame-root-balanced-matching-resilience.md) guaranteed perfect matchings after arbitrary fifteen frame punctures and up to 28 losses per remaining vertex; a 32-loss example failed Hall. The following exact 31-loss cut improves the upper bound by one (the guaranteed threshold is now 28–30).

In the hyperbolic coordinates q(x)=Σ x_{2i}x_{2i+1} mod2, take the following 61 root labels A and 60 frame labels T:
```python
A=[12,226,14,120,224,233,194,11,208,63,56,131,43,53,92,91,173,147,229,172,213,139,200,167,3,141,202,210,252,28,176,44,180,181,156,191,254,122,27,46,140,198,57,75,212,29,216,186,214,225,217,228,50,174,113,253,192,207,121,171,93]
T=[60,1,119,22,250,128,126,204,59,162,221,101,219,227,236,55,69,37,73,24,145,242,143,81,179,40,237,206,161,160,6,183,211,34,5,190,105,16,31,187,36,148,2,203,85,111,15,231,159,100,249,38,72,98,8,152,215,51,41,18]
```
Every A label is anisotropic and every T label nonzero isotropic. The cross-incidence matrix B|A×T has 1786 ones. Root degrees have histogram 25:1,26:2,27:2,28:10,29:19,30:13,31:14. Frame degrees have histogram 26:1,27:4,28:7,29:7,30:18,31:23. Choose any extra 60 frames to retain along with T, delete the other fifteen, and remove the A×T edges. Then each vertex loses at most31 incident edges, but 61 roots have at most60 surviving possible neighbors, violating Hall.

Exact replay:
```python
from collections import Counter
def q(x):return sum(((x>>i)&1)*((x>>(i+1))&1) for i in range(0,8,2))%2
def B(x,y):return ((((x&85)<<1)|((x&170)>>1))&y).bit_count()%2
assert len(set(A))==61 and all(q(a) for a in A)
assert len(set(T))==60 and all(t and not q(t) for t in T)
u=[sum(B(a,t) for t in T) for a in A]
v=[sum(B(a,t) for a in A) for t in T]
assert Counter(u)=={25:1,26:2,27:2,28:10,29:19,30:13,31:14}
assert Counter(v)=={26:1,27:4,28:7,29:7,30:18,31:23}
assert sum(u)==sum(v)==1786
```

## Further necessary constraints for a 29-loss cut

Spectral mixing restricts any possible Hall failure at loss29 to (a,b)=(60,61) or (61,60), and 1733≤e(A,T)≤1740. Degree parity in a shore is not free: u_c=Σ_{a∈A}B(c,a) has parity B(c,ΣA); similarly v_a parity B(ΣT,a). If either sum is zero then all respective degrees are even and the cap29 becomes28, impossible by the mixing bound. The vector u of all135 frame degrees has squared norm bounded by (72a)^2/135+48a(1−a/120); the all120 root-degree vector v by (64b)^2/120+48b(1−b/135).

Combining the allowed odd-counts (64 or72 for u, 56 or64 for v, according to the quadratic type of the sum) with these squared-norm caps cuts possible e to 1736–1740 for (60,61) and 1737–1740 for (61,60). This is only a necessary relaxation: it minimizes squared degrees with specified parity, total sum, and per-vertex cap on the cut, not the actual incidence constraints. It does not yet exclude either cut.

Archive roots: [cut-cycle score parity decomposition](https://github.com/eliottcassidy2000/math/commit/2afd66bf44426946de827bdab26d75d044eb105c), [P7 star 56 Hall obstructions](https://github.com/eliottcassidy2000/math/commit/762f3d1c24bed88da8ce2ceba3fce3c27dbeebbc), [flip-rank balance cutoff at n6](https://github.com/eliottcassidy2000/math/commit/dfd46d3b51b7af70d5847ddbff7ed47b6af7aec0). Exact witness, not a heuristic bound. No Moore57 or prime-gap conclusion follows.
