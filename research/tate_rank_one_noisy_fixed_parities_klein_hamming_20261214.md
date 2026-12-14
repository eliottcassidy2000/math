# Fixed parity repair with one lie: the Klein quadric and the missing perfect bank

In the rank-one dyadic experiment, a known binary reduction \(ww^\mathsf T\) leaves an affine uncertainty space with difference space \(w\wedge V\), \(V=\mathbb F_2^g\). The [clean universal parity result](https://github.com/eliottcassidy2000/abstract-structures/commit/69a9e30697f2659c09f88eefc13a13fbaf7d3fb1) prices a fixed linear bank on \(\Lambda^2 V\), not individual edges or target-dependent parity reads. A bank \(T:\Lambda^2 V\to\mathbb F_2^n\) corrects s false parities and e known erasures on every rank-one target iff
\[
      \operatorname{wt}T(w\wedge u)\ge 2s+e+1
      \quad\text{for every nonzero decomposable }w\wedge u.
\]
This follows from the binary distance criterion within each known affine space, and all nonzero decomposables occur in that collection. Subtracting the known affine offset has no effect on distance.

## Rank four: exactly six fixed parities for one lie

Order the six edge bits as 12,13,14,23,24,34, with 12 the low bit. For \(g=4\), a nonzero wedge x is decomposable iff \(Q(x)=0\), where
\[
 Q(x)=x_{12}x_{34}+x_{13}x_{24}+x_{14}x_{23}.
\]
Indeed its alternating matrix is singular iff its Pfaffian Q vanishes; a nonzero singular alternating matrix in dimension four has rank two, hence is a wedge. In these six coordinates define \(T^{-1}\) by the decimal column masks
\[
              12,\ 22,\ 27,\ 39,\ 41,\ 53 .
\]
Each column has Q=1, and the polar pairing of any two distinct columns is 1, as checked directly in the displayed formula. Therefore
\[
 Q(T^{-1}y)=w+\binom{w}{2}\pmod2,\qquad w=\operatorname{wt}(y).
\]
The polar Gram matrix has zeros on its diagonal and ones elsewhere, and is invertible in dimension six over F_2 (a kernel vector would have every coordinate equal to its total sum, hence be zero). Thus the masks are a basis. Every nonzero decomposable is sent to weight 3 or 4, correcting one lie with only six fixed parities. Equivalently the forward bank is given by row masks 27,13,33,46,50,60, taking binary inner products with the input. Exhaustive replay over the 64 inputs checked the identity and all 35 nonzero decomposables.

Each star has dimension three, so eight possible words each need \(1+n\) disjoint binary one-error replies; at n=5 this requires 48>32. Six are therefore sharp. With **one lie and one erasure**, append the overall parity: weights 3 and 4 both become 4. Puncturing an erased coordinate must leave a one-lie bank, so seven are sharp. This is a Klein-quadric compression: the parity masks deliberately send all low-weight one- and two-bit errors outside the decomposable cone, instead of encoding the whole wedge space by a distance-three code.

## Rank five: seven is impossible even though the sphere count permits it

Suppose a length-seven linear bank corrects one lie for all known stars. Each star has dimension four and its image is a binary [7,4,3] perfect Hamming code. Indeed a rank-three parity-check matrix for the image must have seven distinct nonzero columns. They sum to zero, so the all-one word belongs to every star image, irrespective of the labeling of the seven positions.

There are 31 stars, one per nonzero w. Count pairs \((w,x)\) with \(x\in w\wedge V\) and \(Tx=\mathbf 1\). Injectivity on each star gives exactly 31 pairs. On the other hand each nonzero decomposable \(x=v\wedge u\) belongs to precisely **three** stars, those indexed by the three nonzero vectors in its two-plane. Thus the count must be divisible by three. Contradiction. The same argument applies to any odd g for which \(g-1=2^r-1-r\) and a perfect Hamming length \(2^r-1\) is proposed.

Nine fixed parities do suffice in rank five: apply the [five-bit clean compression](https://github.com/eliottcassidy2000/abstract-structures/commit/69a9e30697f2659c09f88eefc13a13fbaf7d3fb1), then encode by a binary [9,5,3] code, obtained from a full rank 4-by-9 check matrix with nine distinct nonzero columns. Thus the interval is **8–9** here; length eight is not settled below.

One **erasure alone** has exact cost \(g+1\) whenever \(g\ge3\): puncturing any coordinate must leave at least g by the clean theorem, and appending the overall parity to the clean g-bit map is sufficient. This erasure statement does not assert a general single-lie optimum.

The Fano/Hamming count here is a triple-incidence argument on decomposable wedges. It is distinct from [noisy fixed individual edge reads](https://github.com/eliottcassidy2000/math/commit/bf4e4d91883e2d9858bc8dd02e23858e1f0e9925), whose costs are governed by cuts on a target support, and from adaptive edge probes.
