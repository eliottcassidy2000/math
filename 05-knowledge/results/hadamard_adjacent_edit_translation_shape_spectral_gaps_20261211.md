# Adjacent-edit hole kernels: translation and shape have different second eigenvalues

Use the [fixed-rank hole kernel](https://github.com/eliottcassidy2000/math/commit/83669af94d47f3d1ac76cd2bb5cbd50b6ce1a5d3). Its eigenvalues are (k+∑_r e^(2πir/n))/n over k distinct centered grid frequencies r, integral for odd k and half-integral for even k, taken modulo n. The ground set is the consecutive centered block G={−(k−1)/2,...,(k−1)/2}; write D_k=sin(kπ/n)/sin(π/n). The physical rotation quotient retains only the sets whose frequency sum is 0 modulo n, because the twisted exterior rotation is the permutation of labeled hole sets.

## Exact labeled gap, all 1≤k<n

The second largest eigenvalue modulus in the labeled bank is exactly

    |k + D_k e^(2πi/n)| / n.

To see this, project k+∑ z_r on an arbitrary direction θ. Ignoring the constant projection k cos θ, the optimizing subset consists of the k roots nearest θ, so it is a rotated consecutive block. If θ is outside the central Voronoi interval [−π/n,π/n], such a block may be chosen different from G. Every noncentral rotated block has norm no larger than that of the shifts by ±1 (their center is closest to angle zero). For θ inside that interval the best non-ground choice is to swap the farthest member of G with the nearest outsider. For θ>0 this shifts the block by +1, and for θ<0 by −1; boundary ties give the same support bound. At θ=0 the two shifts give the second support value as well. Maximizing over θ gives the displayed modulus, attained by the rotated blocks. This proof uses a directional support bound, not an ordering of complex eigenvalues by real part.

## The physical shape gap, exactly for fixed width in the dilute range

For k≥2 and n≥16S, where S=k(k²−1)/12+2k, the second modulus on the rotation quotient is

    [k+D_k−4 sin(kπ/n)sin(π/n)] / n.

It is attained by moving the two outer frequencies of G one notch outward symmetrically. This excitation has momentum zero; the singly shifted labeled mode does not. The bound n≥16S is a sufficient condition, not a sharp density threshold. The formula in fact agrees with direct small enumerations even outside that sufficient range.

Here is a way to prove it without assuming the maximizing shape is symmetric. Write z=2π/n and choose signed representatives |r|≤n/2. The proposed excitation has ∑r²=S, its imaginary part is zero, and its modulus before division by n is at least 2k−z²S/2. For any contender with W=k+∑e^(izr) at least that large, the identity for 2k unit points (k of them at 1) gives

    4k²−|W|² ≥ k∑|e^(izr)−1|² ≥ (16k/n²)∑r².

It follows that Q=∑r²≤(π²/2)S<5S. Its integer momentum satisfies |∑r|≤√(5kS)<n, hence the modular condition is **ordinary** equality ∑r=0.

In increasing order write r_i=r_i^G+d_i. The d_i are nondecreasing integers of sum zero. If they are not all zero, every proper prefix sum is ≤−1. Summation by parts gives ∑ r_i^G d_i≥k−1, and ∑ d_i²≥2. Therefore Q≥S, with equality only for (−1,0,...,0,1), the proposed excitation. All other nonground choices have Q≥S+1 (the square difference is integer for either grid).

Write W=A+iB. The zero sum removes the leading imaginary term. Taylor remainder bounds give

    A ≤ 2k−z²Q/2+z⁴Q²/24,
    A ≥ k,
    |B| ≤ z³Q^(3/2)/6.

The assumed n≥16S gives z²Q/k≤2, so |W|≤A+B²/(2A)≤2k−z²Q/2+(5/72)z⁴Q². Since Q≤5S, the error is strictly smaller than z²/2 under the same n bound. Thus no Q≥S+1 can tie the candidate. Substituting its two moved endpoints and using the cosine difference identity gives the exact second modulus claimed.

For fixed k≥2 as n grows, the absolute gap between the first and second normalized eigenvalue moduli is asymptotic to kπ²/n³ on the labeled bank and 4kπ²/n³ on the shape quotient. Thus forgetting translation speeds up the asymptotic second-mode relaxation by a factor of four in this regime. The two-hole case has the same stated shape formula for every n≥4 directly: momentum zero means a pair of opposite signed frequencies, and the next inward-to-outward pair uses ±3/2. There is no claim for density k/n bounded away from zero beyond the labeled formula.

The slow translation and shape modes are therefore genuinely different retained information even though the leading rate and quasi-stationary chord law agree after quotienting.
