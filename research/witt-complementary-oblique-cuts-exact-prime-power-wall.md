# Complementary strict Witt cuts are exact prime-power wall detectors

This is an exact finite complement to the [first-order oblique facet formula](https://github.com/eliottcassidy2000/absolute-shtuka/blob/15e083335b58d53041c89c46b1636c60e07b5422/sources/effective-ridout-witt-oblique-facet-primitive-score.md). Take m≥2 slots, weights (1,p,…,p^r), r≥1 and exact total N=e p^r. Let A count the full bank. Count R₋ and R₊ on opposite strict sides of one rational plane w·s=b in the free simplex coordinates, w primitive integral, b=u/v reduced with v>0. Assume the plane intersects the open simplex. Then
```
A − R₋ − R₊ = the exact weighted count on the plane.
```
There is no approximation in the subtraction. In particular:

* If v does not divide e p^r, the difference is **zero at every degree**.
* If v divides e p^r and e is sufficiently large (uniformly in p), the difference is nonzero. Its proportion of A is B/(I e p^r) times 1+O(1/e), where I is the unrestricted integral of f=∏s_i^r and B is its integral on the plane in primitive lattice facet measure.
* Set d=v/gcd(e,v). If d=1 every prime eventually registers the wall; if d=ℓ^h, ℓ prime, precisely p=ℓ registers it when r≥h; if d has two distinct prime factors, **no prime** registers it. Thus opposite strictly clipped counts can separate a divisibility signal from every carry, including higher-order bulk carries. Taking a joint product denominator cannot detect the union of its prime factors.

## Proof and uniformity

The first m−1 unnormalized slot totals t are integral, and the wall equation is w·t=N u/v. Integrality is necessary; primitivity makes w:ℤ^(m−1)→ℤ onto, so whenever that right hand side is integral the wall is a translate of the full kernel lattice. Choose a fixed integer vector z with w·z=1 and a basis for the kernel. The translate has covering radius bounded in lattice units independently of N and the phase. A small closed ball on the plane inside the open simplex, dilated by N, therefore contains a rank-(m−2) lattice patch for all sufficiently large N. For m=2 it contains the unique marked point. Every point has positive weight since the unit coordinate in each slot can absorb any nonnegative slot total.

Let H(t) count one slot. For each non-unit variable, use scaled coordinates p^j x_j/N for j=1,…,r; the remaining unit variable is determined by t. Boxes above those lower corners sandwich the simplex of side t/N between itself and one enlarged by Σ p^j/N≤2/e. Therefore, uniformly for 0≤t≤N,
```
H(t) = [e^r p^(r(r−1)/2)/r!] · [(t/N)^r + O(1/e)].
```
The product over slots replaces f by a uniform O(1/e) error after removing the common multiplier. Riemann sums in the ambient lattice have leading factor N^(m−1); on the translated wall lattice they have N^(m−2) with measure divided by ||w||. Their normalized errors are O(1/N), uniformly in the translate, by bounded fundamental cells meeting the boundary and Lipschitz control on interior cells. Since I and B are positive, the ratio has the stated relative error. For a nonprimitive supplied normal one must divide the **cutoff as well** by the gcd of the normal entries before applying the test.

In the existing oblique example, 2s₁+s₂=1/2 and odd e isolate p=2 at any positive r. Replacing the threshold by 1/9 and taking e coprime to 3 instead isolates prime 3 only at r≥2. With denominator 6 and e coprime to 6 the two strict chambers cover the entire bank, for every prime, even though their real wall is nonempty. These are marked count identities, not a shtuka comparison or a proof of global descent.

```js
function wall(p,r,e,w,u,v) {
 const N=e*p**r, H=Array(N+1).fill(0n); H[0]=1n;
 for(let j=0;j<=r;j++)for(let t=p**j;t<=N;t++)H[t]+=H[t-p**j];
 let a=0n,lo=0n,hi=0n,eq=0n;
 for(let s=0;s<=N;s++)for(let t=0;t<=N-s;t++){
   const z=H[s]*H[t]*H[N-s-t], d=v*(w[0]*s+w[1]*t)-u*N;
   a+=z; if(d<0)lo+=z; else if(d>0)hi+=z; else eq+=z;
 }
 if(a-lo-hi!==eq)throw Error("partition");
 return eq;
}
for(const p of [2,3,5,7])for(const r of [1,2,3]){
 if((wall(p,r,1,[2,1],1,2)>0n)!==(p===2))throw Error("half");
 if((wall(p,r,1,[2,1],1,9)>0n)!==(p===3&&r>=2))throw Error("ninth");
 if(wall(p,r,1,[2,1],1,6)!==0n)throw Error("mixed denominator");
}
```
