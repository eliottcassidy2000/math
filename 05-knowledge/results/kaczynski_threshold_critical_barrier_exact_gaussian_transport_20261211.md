# Exact Gaussian distance for the critical signed-barrier law

2026-12-11. In Euler's pressure transition let Y_c=-B_1-2 L_0(1), where X=B+L_0-L_c+c is Brownian motion reflected on [0,c], started at c, and L_0,L_c are the Skorokhod regulators. [Hadamard's Robin resolvent](hadamard_flop_robin_critical_pressure_resolvent_20261211.md) gives the whole law in time transform. Its Gaussian error in optimal absolute transport has a particularly simple positive formula. If G is standard normal, put phi its density, barPhi its upper tail, and F(a)=phi(a)-a barPhi(a). Then exactly

    W_1(Law(Y_c), Law(G)) = -E Y_c
                         = 8 sum_(j≥0) F((2j+1)c).

In particular as c→∞ the distance is asymptotic to 8 phi(c)/c². This measures the actual error on the crossover scale, not only a central limit statement. In the opposite direction it is 1/c−c/3+O(c exp(-π²/(2c²))) as c↓0 (the uncentered law is diverging there). These laws are for iid fair barriers and the Brownian critical scaling.

## A coupling that is already optimal

With the same driving B, Y_c≤−B_1. Absolute transportation cost is at least the absolute difference of means, and this coupling attains it exactly. It reduces the problem to 2 E_c L_0(1). Also before the lower hit the reflected process is c+B_t−sup_(s≤t) B_s (with the supremum at least zero). Thus the same coupling gives total variation distance at most Pr(sup_(t≤1)|B_t|≥c), at most 4 barPhi(c): the upper-wall distance before the hit is a singly reflected Brownian motion. That bound is separate from the exact Wasserstein distance.

## Reflected Green function evaluation

The expected regulator satisfies

    E_c L_0(t) = (1/2) integral_0^t p_s(c,0) ds,

with p the Neumann heat kernel for generator (1/2)d²/dx². This normalization also follows by applying Itô's formula to a smooth test function whose derivative is one at 0 and zero at c and then integrating the heat equation by parts. By reflected Gaussian images, p_s(c,0)=4 sum_(j≥0) phi_s((2j+1)c), where phi_s is the N(0,s) density. The factor four comes from the two copies of the antipodal boundary point, and the positive and negative odd images. Since

    integral_0^1 phi_s(a) ds = 2[phi(a)-a barPhi(a)],

this gives the positive series above. The integral identity follows by differentiating E[(B_t-a)_+] in t, or by direct substitution. Integration by parts in the positive tail gives F(a)~phi(a)/a², and the higher odd images are geometrically negligible for large c.

For small c use instead the Neumann spectral expression

    p_s(c,0)=1/c + (2/c) sum_(j≥1)(-1)^j exp(-π² j² s/(2c²)).

Integrating gives

    2 E_c L_0(1)
      = 1/c − c/3 − (4c/π²) sum_(j≥1) (-1)^j exp(-π² j²/(2c²))/j²,

using sum_(j≥1)(-1)^j/j²=−π²/12. The summation after integrating is absolutely convergent. Thus the two forms provide fast positive-image or signed-spectral evaluations on opposite sides of the same pressure transition.
