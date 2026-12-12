# A Pollock height bound with completely arbitrary offset functions

For T(n)=n(n+1)(n+2)/6, a **menu** selects one second center E(D)≥D and one singleton S(D)≥1 for each smaller center D≥1. The indices are D−1±a, E−1±b, S−1, with 0≤a<D and 0≤b<E. No limiting slope, regularity, or bound on the offsets is required. The bound is uniform even for menus chosen anew for each height cutoff X.

**Theorem.** One such menu hits asymptotically at most 0.386 X of the integers up to X. Two arbitrary menus cannot cover all large targets. If the singleton always satisfies S≥9D/8 (or fails at only o(Y) centers D≤Y), the bound improves to 0.332 X: even three such menus cannot cover all large targets.

## Drop the function, not the inequalities

The sum of the five terms is exactly

    (D³+E³−D−E)/3 + (S³−S)/6 + D a² + E b².

All three marked indices are O(X^(1/3)) for a representation ≤X (each pair’s average center is bounded by its larger index). Now hold (D,a,b) fixed. It names at most one target within a menu. But to upper-bound the number of triples we may **relax** the menu and take the cheapest possible E and S for those coordinates. The physical bounds force E≥max(D,b), S≥μD with μ=0 or 9/8. Scale a=Dx and b=Dw. Dropping the linear terms costs only O(X^(1/3)), and the surviving lower bound is D³ times

    f_mu(x,w) = 1/3 + x² + max(1,w)³/3 + max(1,w)·w² + μ³/6.

The relaxed lattice triples are bounded by the volume of a homogeneous chamber, with x∈[0,1], w≥0. The Jacobian is D²; integrating D gives

    V_mu = (1/3) int_0^1 int_0^infinity [1/f_mu(x,w)] dw dx.

To justify the lattice-volume bound, first use scaled D≥epsilon, where the truncated chamber is a bounded Jordan domain. Its boundary is a finite union of algebraic surfaces and pieces of planes. For D<epsilon X^(1/3), there are O(epsilon² X + X^(2/3)) triples since a≤D and b=O(X^(1/3)). Take epsilon to zero. Likewise an exceptional o(X^(1/3)) set of centers contributes o(X) triples, uniformly over choices of E,S. This applies to arbitrary menus because their image sizes are bounded by the *same* geometric lattice set, not by any approximation to their graphs.

## Exact rational integral certificate

On w≥4, f_mu≥4w³/3, giving a tail ≤1/128 after the outer factor 1/3. On [0,1]×[0,4] the integrand decreases in x and w, so a left rectangle sum with steps 1/128 is an upper bound. These rational computation checks round each entry upward before summing.

```js
const N=128, D=128n, Q=10n**9n;
for (const [U,V,bound] of [[0n,1n,386n],[9n,8n,332n]]) {
 let sum=0n;
 const den=6n*D**3n*V**3n;
 for(let i=0;i<N;i++)for(let j=0;j<4*N;j++){
  const a=BigInt(i), b=BigInt(j);
  const F=j<N ? 4n*D**3n+6n*D*(a*a+b*b)
              : 2n*D**3n+6n*D*a*a+8n*b**3n;
  const d=F*V**3n+U**3n*D**3n;
  sum+=(Q*den+d-1n)/d;
 }
 const scale=3n*D*D*Q;
 if (1000n*(128n*sum+scale)>=128n*scale*bound) throw Error("bound");
 console.log(String(sum)); // 18577833923583, 15892827541603
}
```

The bound does not apply when the larger center or the singleton is allowed to depend independently on a,b or the target. Choosing at least one of them from a second register is therefore a structural alternative to adding more one-center menus. Compare the [stagger's local universality](https://github.com/eliottcassidy2000/math/commit/ed888b3a1cd7729daacb860530076570173e77db) and the stronger counts for [fixed limiting proportions](https://github.com/eliottcassidy2000/math/commit/1f9b61183fa05da16aaa79e6073165705e131287).

## Taller-center indexing: arbitrary functions still fail in pairs

Let E now be the free address and let the smaller center D and singleton S be arbitrary functions of E. With x=a/E and y=b/E, both in [0,1], relax D to a, and S to μE (μ=0 if unrestricted). The corresponding chamber lower bound is E³ g_mu(x,y), with g_mu=1/3+y²+4x³/3+μ³/6; its volume is (1/3) times the integral of 1/g_mu over the unit square. The same bounded Jordan argument applies, here without an infinite-w tail. Exact upper sums on the 128×128 left grid, scaled by 3·128²·10^9, have respective numerators 21189275833905, 16148472166000 and 11539221880768 at μ=0,17/16,3/2. These are respectively below 0.432, 0.329 and 0.235. To reproduce, loop i,j from 0 to 127 in the preceding code, take F=2D³+6Dj²+8i³, and omit the tail term.

Thus even two arbitrary menus that mix smaller- and taller-center indexing cannot cover the integers. For taller-indexed menus, three fail if the singleton is at least 17/16 the taller center except sparsely; four fail at 3/2. This extends [Littlewood's taller-address fixed-limit calculation](https://github.com/eliottcassidy2000/math/commit/b3383caeba3026af3efcac6fd180c14e687e2ac8) to wild schedules; it does not replace the sharper fixed-limit numbers.
