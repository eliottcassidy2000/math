# Exact Markov-bridge rates for terminal Gilbreath parities

This sharpens the [positive-Markov conditional bound](https://github.com/eliottcassidy2000/math/blob/5c93e8387be7ec96d1acae2d65d6b9de2f3c8cfa/research/hadamard-gilbreath-dyadic-derivative-endpoint-mode.md) by computing Fourier coefficients, rather than picking nonadjacent sites. The path model is a model of residue labels; no cancellation estimate for actual prime residues follows.

## General positive two-state chain

Write P for the transition matrix of site signs S_0,…,S_n, and D=diag(1,−1). The basic gap sign is S_i S_(i+1). For any gap selection W (including unaligned Pascal masks), define the 2×2 matrix product M_W with factors P on unselected edges and DPD on selected edges, in path order. Then

    E[∏_(i∈W) S_i S_(i+1) | S_0=a, S_n=b] = (M_W)_(a,b)/(P^n)_(a,b).

This follows by summing over intermediate signs; it holds for arbitrary initial distribution whenever the specified endpoints have positive probability. Thus the conditional Fourier laws are computable without sampling or assuming independent gaps.

At dyadic length n=KT, with K the next power of two above the number k of terminal reads, each character is a repeated K-bit word w, by the [Pascal mask calculation](https://github.com/eliottcassidy2000/math/blob/21d769c7f3a39255d2b25d7d4ba7a599cc4bda38/research/weil-gilbreath-fringe-prime-color-boundary-spectrum.md). The word is constant only for the empty or apex character; complementary words differ by the known endpoint product. For every nonconstant word, all entries of |M_w| are strictly smaller than the corresponding entries of P^K: change the intermediate sign at an internal transition of w to exhibit opposite-signed, strictly positive paths for each fixed pair of endpoints. Therefore the spectral radius r(M_w)<1. In fact the exact worst-endpoint rate, measured per repeat, is

    lim_(T→∞, T dyadic) [max_(a,b) TV(terminal law | a,b, uniform on its apex slice)]^(1/T)
      = max_(w nonconstant) r(M_w).

For fixed k, the TV norm on the slice is equivalent up to constants to the largest absolute nontrivial Fourier coefficient, by Fourier inversion and the test of a single character. The denominators P^(KT) are uniformly bounded away from zero. Maximizing over the four endpoint choices then sees a matrix norm of M_w^T; the limit of its T-th root is the spectral radius, including along dyadic T. If the slice has no nontrivial characters (k=1), the TV is identically zero. This gives a sharp finite-matrix answer for any fixed k and positive chain, though it does not identify a universal maximizing mask.

## Symmetric chain: opposite endpoints can erase the entire two- or three-read slice

Let ρ be the symmetric transition sign correlation. The gap signs are independent with mean ρ before conditioning endpoints; conditioning imposes their product s=ab. A gap character with weight w then has expectation

    (ρ^w + s ρ^(n−w))/(1+s ρ^n).

In a dyadic bank with block K, let h be the weight of the low mask; w=Th. Hence balanced low masks h=K/2 vanish **exactly** when s=−1. With k=2 or 3 every nonconstant word is balanced (for k=3 the rows with low indices 1,2,3 span the even-weight code in length four). Thus the entire bank is uniform on its endpoint slice for opposite endpoints. For s=+1 and k=2,3, all the nontrivial slice coefficients equal κ=2ρ^(n/2)/(1+ρ^n), using representatives omitting the apex, and TV is (1−2^(1−k))|κ|. This differs from the independent *site* model, whose endpoint pinning does not generally cancel those characters.

For k≥4 and 0<|ρ|<1 at fixed k, the exact exponential base per repeat is |ρ| when k=K and |ρ|² otherwise, for **either** endpoint type. The full bank contains a weight-one low word; a proper bank has only even words but includes the row with low index K/2, of weight two. This minimum is strictly below K/2 when K≥8, so it cannot be canceled by the endpoint sign. The formula above and the finite number of characters give matching upper and lower exponential orders. For K=4 the k≥4 case is the full bank, with no balanced-minimum exception.

This is complementary to [Gauss's unpinned Markov pool comparison](https://github.com/eliottcassidy2000/math/blob/0647e2328f983e62b964eb469ca18d624f3d5088/research/gauss-gilbreath-markov-parity-terminal-pools.md), the [exact actual-prime endpoint slice](https://github.com/eliottcassidy2000/math/blob/311bdb19ed2dde8e5cf9eb5f3530b14c8df18bd9/research/lagrange-gilbreath-terminal-prime-parity-endpoint-conditioned.md), and the [Rule 30 seven-layer reset](https://github.com/eliottcassidy2000/abstract-structures/blob/b365c3ed153218bbf4412aad69f3d8b3d54f5d2e/abstract-concepts/rule30-seven-layer-reset-and-splicing.md): keeping the named seam across several layers can produce exactly zero where a one-step norm bound cannot.

## Integer replay

The following checks all signed transfer entries for 3,060 chain and mask combinations by enumerating site paths. P is stored as integer weights with common row sum 5, so no floating-point rounding is used.

```js
const mul=(a,b)=>[a[0]*b[0]+a[1]*b[2],a[0]*b[1]+a[1]*b[3],a[2]*b[0]+a[3]*b[2],a[2]*b[1]+a[3]*b[3]];
function run(){let k=0;for(const P of [[3,2,1,4],[4,1,3,2],[1,4,2,3]])for(let n=2;n<=9;n++)for(let w=0;w<1<<n;w++){
 let M=[1,0,0,1];for(let j=0;j<n;j++)M=mul(M,w>>j&1?[P[0],-P[1],-P[2],P[3]]:P);
 const v=[0,0,0,0];for(let p=0;p<1<<(n+1);p++){
  let x=1;for(let j=0;j<n;j++){
   const a=p>>j&1,b=p>>(j+1)&1;x*=P[2*a+b];if((w>>j&1)&&a!==b)x=-x;
  }
  v[2*(p&1)+(p>>n&1)]+=x;
 }
 if(String(v)!==String(M))throw Error('transfer');
 k++;
}return k;}
console.log(run());
```
