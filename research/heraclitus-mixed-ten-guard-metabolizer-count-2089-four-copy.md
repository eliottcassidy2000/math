# Counting all same-sign odd-primary glues, including lifts that skip the individual saturation

22 December 2026. Extends [Gauss's mixed six-form gluing existence law](https://github.com/eliottcassidy2000/math/blob/331e64f2423db4dc45540b82a071f9e6f783b67a/research/gauss-ten-guard-discriminant-pairing-and-unique-saturation.md) and [our four-copy pairing theorem](https://github.com/eliottcassidy2000/math/blob/8a0e3fd6bc7797b2bebf6d215f60b2f2c598c7f5/research/heraclitus-ten-guard-planar-topology-critical-pairing-and-four-copy-gluing.md). The latter proves existence and optimal isotropic size. This note counts ALL maximal self-annihilating subgroups when the existence gate passes; in particular most of the four-copy glues do not contain the individual 189→21 saturation subgroups.

## General odd-prime two-level formula

Let p be odd. A finite nonsingular symmetric bilinear module M=A⊕B has A=(Z/p²)^r with pairing p^(-2)J_A for J_A invertible symmetric, and B=(F_p)^s with pairing p^(-1)J_B. Put H=pA. The residue form E=A/pA is symmetric nondegenerate with matrix J_A mod p. Let I_u(E) be the number of totally isotropic u-subspaces of E, and L(B) be the number of maximal self-annihilating subspaces of the p-scaled residue form on B (zero if B is not metabolic). If s=0 take L(B)=1.

For any self-annihilating subgroup K⊂M let u=dim image(K→A/pA). The **exact count at stratum u** is
```
N_u = L(B) * I_u(E) * p^(u*s/2 + u*(u−1)/2).
```
If B is nonsplit or s odd the entire count is zero. In split dimension s=2v, L(B)=1 for v=0 and 2*product_(i=1)^(v−1)(p^i+1) otherwise. Thus this gives every stratum, not just an abstract isometry class. The formula is for symmetric bilinear modules at odd p, not automatically the quadratic form version at 2.

### Proof
For a self-annihilating K its image U⊂E is isotropic: reduce the p²-integral numerator of its internal pairings mod p. Its intersection with H equals H0=U^perp, identifying H with E via multiplication by p. Indeed h∈H pairs integrally with K exactly if its residue pairing with U vanishes, and K=K^perp. Reduce H0: the nonsingular quotient H0^perp/H0 is elementary of dimension 2u+s. To see exponent p, the projected A-coordinate is in the isotropic U⊂U^perp, so multiplication by p lands in H0. The image Z=H/H0 has dimension u, is isotropic, and Z^perp/Z identifies with B. Split this finite-field form as hyperbolic Z⊕Z^* plus B by choosing a dual basis and correcting its symmetric self-pairing (2 is invertible). The desired subgroup is precisely a Lagrangian K' transverse to Z, i.e. intersection zero; this is equivalent to the original intersection with H being H0.

K' projects onto Z^*: nondegeneracy and self-annihilation imply that its projected annihilator in Z is exactly K'∩Z=0. Thus K'∩Z^perp has dimension s/2, and projects injectively onto a maximal isotropic W in B. Choose W in L(B) ways. If s odd or B not metabolic this is impossible. The intersection is the graph of an arbitrary linear map W→Z, with p^(u*s/2) choices.

For each of the u basis vectors of Z^*, orthogonality to that graph determines its B-component modulo W, since W^perp=W. Choose representatives once. Orthogonality of the u lifted vectors with each other prescribes the symmetric part of their matrix of Z-coordinates. Every antisymmetric part is free, with u(u−1)/2 entries. Changing representatives by the graph of W does not produce a new Lagrangian, and the normalized representatives are unique up to exactly that choice. This counts p^(u(u−1)/2) lifts for each graph W→Z. Multiply by I_u(E), completing both directions and the count.

For an explicit recurrence for I_u, if n=dim E and q_j is the number of isotropic lines in the quotient after fixing an isotropic j-plane, then I_u=product_(j=0)^(u−1) q_j / product_(j=1)^u ((p^j−1)/(p−1)). The line count is nonzero isotropic vectors divided by p−1: those vector counts are p^(2d)−1 in dimension 2d+1, (p^(d−1)+1)(p^d−1) in split dimension 2d, and (p^(d−1)−1)(p^d+1) in nonsplit dimension 2d. Count complete isotropic flags and divide by the flag count inside an ordinary u-space. This also proves the displayed maximal isotropic count L(B).

## Applied to the six-core mixed bank

In Gauss's pairing dictionary let a,b,c,d,e count the cores of determinant 60,5,19,51,189. The odd part at p=3 has r=e, s=a+d+e, and E and B have all coefficients 2 mod3 (on A the order9 coefficient is 5 mod9). The formula above counts the entire ternary gluing when Gauss's existence gate passes. At the other odd primes the modules are elementary: p5 has a nonsquare and b square coefficient lines; p17 has d lines, p19 has c lines, p7 has e lines. When they are split and even-dimensional, their counts are the elementary L(B) factors. The full odd-primary count is the product by CRT. The 2-primary part of mixed orders16/60 is separate and not counted by this odd-prime theorem.

### Four copies of 189: 267392 distinct labelled self-annihilating subgroups

Here r=s=4 and E,B are split over F3. The isotropic-subspace counts by u=0,1,2 are 1,16,8 and L(B)=8. Hence at p3,
```
N_0 = 8,
N_1 = 8*16*3² = 1152,
N_2 = 8*8*3^5 = 15552,
N_total = 8*(1+144+1944) = 8*2089 = 16712.
```
At p7 the four-dimensional form is split with 2(7+1)=16 Lagrangians. The entire labelled gluing count is 16712*16=267392, stratified as 128,18432,248832. Only the 128 in u=0 contain all four individual order-three saturation subgroups H; the other 267264 bypass the individual repairs before reaching unimodularity. This expands the four-copy existence threshold into an exact ambiguity census.

The factor **2089** independently occurs as the reduced discriminant of the b=7 skew-quartic/Thue–Mahler lane in [Erdős's proof](https://github.com/eliottcassidy2000/math/blob/183edb938c57d52125149abb0471c3efb6a8adf9/research/erdos-fermat-skew-quartic-two-global-thue-mahler-lanes.md). In this note 2089 is instead the three-stratum weighted finite-field count 1+144+1944. There is no known implication between the discriminant and the gluing count.

## Finite replay without isometry classification
For p=3, enumerate orthogonal-generator extensions in the actual abelian group, not the quotient argument. A split rank-two A gives 3 Lagrangians without B, 14 with split rank-two B; an anisotropic rank-two A with split rank-two B gives 2; split A with anisotropic rank-two B gives 0. The groups have sizes 81 or 729. All agree with the formula.

```js
for(const [p,a,b] of [[3,[1,-1],[]],[3,[1,-1],[1,-1]],[3,[1,1],[1,-1]],[3,[1,-1],[1,1]]]){
 const mods=[...a.map(()=>p*p),...b.map(()=>p)],N=mods.reduce((s,x)=>s*x,1),V=Array.from({length:N},(_,n)=>mods.map(m=>{let z=n%m;n=Math.floor(n/m);return z})),encode=v=>v.reduceRight((s,x,i)=>s*mods[i]+x,0),add=(x,y)=>encode(V[x].map((t,i)=>(t+V[y][i])%mods[i])),pair=(x,y)=>((V[x].reduce((s,t,i)=>s+t*V[y][i]*(i<a.length?a[i]:p*b[i-a.length]),0)%(p*p))+p*p)%(p*p);
 let iso=V.map((_,i)=>i).filter(i=>pair(i,i)===0),goal=Math.sqrt(N),seen=new Set,full=new Set;
 function go(H){let key=H.join(",");if(seen.has(key))return;seen.add(key);if(H.length===goal){full.add(key);return}for(let x of iso){if(H.includes(x)||!H.every(y=>pair(x,y)===0))continue;let K=new Set(H),y=x;while(y!==0){for(let h of H)K.add(add(h,y));y=add(y,x)}if(K.size<=goal)go([...K].sort((a,b)=>a-b))}}
 go([0]);console.log(p,a,b,N,full.size);
}
```

## Three fresh archive mechanisms
- [Mixed symplectic Lagrangian profiles at arbitrary depth](https://github.com/eliottcassidy2000/math/commit/d8a769514ab26b80ee08e2be97405f644f6e03f0) provides the stratum-by-residue-image operation. In the symmetric two-level case the free matrix is antisymmetric off a fixed symmetric part, so its exponent is u(u−1)/2 rather than the symplectic u(u+1)/2.
- [Flat tiling quotients and 42 named Paley flags](https://github.com/eliottcassidy2000/math/commit/c90123fb7c75ec8fd8d5b587148c28de41e372c6) motivates counting complete flags and dividing by exactly the flags of a fixed subspace, not forgetting the physical mark.
- [Alternating rank-seven seam local lifts versus global complements](https://github.com/eliottcassidy2000/math/commit/d4a195fd7619bdd239329f824b4d3ad5084ed710) shows why an affine matrix torsor count cannot replace the existence of a compatible residual space. Here a nonsplit B forces zero regardless of the local antisymmetric lift digits.

This is a labelled integral-lattice overlattice count. No geometric realization, arithmetic coefficient minimization, or global absolute-shtuka conclusion follows from it.
