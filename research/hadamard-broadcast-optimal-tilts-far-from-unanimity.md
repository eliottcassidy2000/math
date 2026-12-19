# Worst-history optimal tilts are not small perturbations of unanimity

In the asymmetric binary tangency case, the [unanimous punctured boundary](./hadamard-broadcast-critical-extreme-punctured-boundary.md) gives next-leaf TV of order 2^(-n)/n². [Mixed or thinned data](https://github.com/eliottcassidy2000/math/blob/32ecc37f367ba333e51947438e0239a27eb94f88/research/weil-broadcast-physical-tilt-dichotomy-and-boundary-mesh.md) attain order ρ^n with ρ>1/2. How far from unanimity must such a boundary move?

For a positive homogeneous binary channel, fix a unanimous sign whose limiting downstream field is x_end. Suppose x_end differs from the unique free maximizer x_peak of φ'. This holds at the asymmetric discriminant equality for either unanimous sign. For any family of named histories on depth-n trees with a nominated unread leaf and next-read TV at least ρ^n exp(−o(n)), the history must differ from the unanimous boundary at
```
exp[(log(1/ρ)−o(1)) n]
```
or more physical leaf addresses. Both flips and omissions count, except that the nominated target leaf is omitted from the reference as well. In particular changing only polynomially many labels cannot produce the optimal exponential base.

## Proof

The exact conditional influence is a product of φ'(H_j) along the nominated path, as in the [side-field construction](https://github.com/eliottcassidy2000/math/blob/03ecfc0358021a6ef6c821fc8805256d955180a5/research/shannon-broadcast-attainable-interior-optimal-tilts.md). Outside any fixed neighborhood of x_peak, the strictly unimodal continuous derivative is at most (1−ε)ρ for some ε>0. Therefore all but o(n) vertices along any history achieving the stipulated base have downstream fields in that neighborhood. There is such a vertex at depth j=o(n) (even when the named spine is selected from the transcript), so its remaining height is h=n−o(n).

At that vertex the field for the punctured unanimous reference tends to x_end as h grows. Its difference from the constructed history is at least a fixed positive number, by choosing the neighborhood small compared with |x_peak−x_end|. Removing or flipping one leaf h edges below it changes its message by at most C_K ρ^(h−1), uniformly in all other observed leaves, by the [single-read increment lemma](https://github.com/eliottcassidy2000/math/blob/b534a493176555f96821461d432986a8709cddca/research/euler-asymmetric-tilt-has-logarithmic-depth-budget.md). A flip can be treated as a deletion followed by an insertion. Telescope across the differing addresses, counting only those below the selected vertex. At least c_K ρ^(−h) such addresses are needed. This proves the global Hamming lower bound and uses no probability independence or assumption of a fixed target selected in advance.

The statement only prices how different an extremal transcript must be from unanimity. It does not show that the new exponent is attainable by making just that many modifications, nor say how probable any attaining pattern is.
