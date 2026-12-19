# Simultaneous Pollock target classes lose most pairs

The [all-prime fifth-slot theorem](https://github.com/eliottcassidy2000/math/blob/2d1c375e0b689900129be0147f2093bb7b84f2fe/research/hadamard-pollock-all-prime-bare-images-and-fifth-term.md) allows either solid law to choose its own center and singleton. Require the **same five shifted indices** for the tetrahedral and octahedral totals. With Q divisible by the three-transfer bank, independently all residue classes work, but together only **25,516,869 of 133,564,249 ordered residue pairs** work mod M=7·13·127. Below is the exact all-power law. This is a joint-chart restriction, not a restriction on Pollock representations using independent indices.

## Eliminate the common singleton

For shifted index n let T(n)=(n³−n)/6 and O(n)=(2n³+n)/3. Their exact identity is O(n)−4T(n)=n. The shared quartet (a+x,a−x,3a+y,3a−y) has index sum 8a, so for desired totals (N_T,N_O), set S=N_O−4N_T; then the singleton is n=S−8a. When Q=0 modulo a bank prime power, the tetrahedral congruence becomes
```
N_T = T(S) − 76a³ + 32Sa² − 4S²a.
```
The change (N_T,N_O)↦(N_T,S) is invertible. For fixed S depress the cubic with a=z+8S/57; ignoring the target translation, it becomes
```
g(z,S) = −76 [z³ − 21(S/57)² z].
```
All denominators are units at 7,13,127.

## Prime-power fiber sizes

Write I_p(k,S) for the number of possible N_T residues at fixed S mod p^k, with I_p(0,S)=1. Put C_p=(p−1)/3.

- At 13 and 127 when p does not divide S, the sizes are 9·13^(k−1) and 85·127^(k−1), respectively. Scaling removes the unit S, and the derivative never vanishes: a zero would make 7 a square. The base image sizes are checked below, and each reached base residue fills its entire cylinder.
- When p divides S at any of the three primes, the z-unit classes give exactly C_p p^(k−1) images: they are the nonzero cubes after scalar rescaling mod p, and the derivative on those input classes is a unit. In the z=0 mod p class divide z and S by p and factor out p³. This adds 1 image if k≤3, and I_p(k−3,S/p) if k>3.
- At p=7 and unit S, the z-unit classes again contribute 2·7^(k−1). For z=7w, write t=S/57. Then g(7w,S)=−76·7²(7w³−3t²w). The bracket is bijective mod every power of 7 by its nonzero linear reduction and unit derivative. This adds exactly 7^max(k−2,0) images, all multiples of 7² when k≥2.

Summing I_p(k,S) over S and multiplying by CRT gives the exact joint image for arbitrary positive exponents at the three primes. At the first digits the local counts are 21, 113, 10753. At arbitrary depths these are counts of actual chart outputs in residue classes: choose a fixed quartet norm 4m with m the combined modulus, represented by the product of prime generators as in the [three-bank residue construction](https://github.com/eliottcassidy2000/math/blob/18ee1e0ad1f73dca8dd0f8aac6890e80d65d8adb/research/erdos-pollock-three-transfer-target-residue-coverage.md). Lift the two residue choices a,n to sufficiently large positive indices so that all five are distinct and nonzero. The relation S is required only modulo m.

For completeness, normalize the summed image by p^(2k). For k≥3 the zero-branch recursion contributes p^(−4) times the normalized image at depth k−3: S/p has p² lifts, and N_T loses three digits. The resulting limiting local proportions at 7,13,127 are respectively **91/300, 169/255, 16129/24195**. Their product is about 13.4%. This is a local simultaneous-index density, not a density of exact simultaneous integer heights.

```js
for(const [p,one,two] of [
 [7,[3,3],[15,15]], [13,[5,9],[53,117]], [127,[43,85],[5335,10795]]
]){
  const sz=(m,S)=>{
    const out=new Set();
    for(let a=0;a<m;a++)
      out.add(((-76*a**3+32*S*a*a-4*S*S*a)%m+m)%m);
    return out.size;
  };
  if(String([sz(p,0),sz(p,1)])!==String(one) ||
     String([sz(p*p,0),sz(p*p,1)])!==String(two))throw Error(p);
  if(p!==7 && Array.from({length:p},(_,x)=>x).some(x=>x*x%p===7))throw Error(p);
}
if(21*113*10753!==25516869 || 11557**2!==133564249)throw Error("CRT count");
```
