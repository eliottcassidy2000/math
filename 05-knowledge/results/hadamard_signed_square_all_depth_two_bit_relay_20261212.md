# The two mixed dyadic bits have a reusable all-depth multiplication rule

Continue the [two-lattice reversed gluing](hadamard_sunrise_signed_square_dyadic_lattice_gluing_20261212.md), writing its ambient Iwahori order I as M=[[a,2b],[c,d]] and its intrinsic comparison order R as the subring cutting out a=d,b=c mod 2. Put δ(M)=(a−d,b−c) mod 2. Then I/R is the two-bit group measured by δ, and R contains 2I.

At every depth k≥1 the two physical lattice readings modulo 2^k jointly identify M modulo 2^k I. On R this loses exactly 2^k I/2^k R, again two bits. In coordinates the two readings determine a,b,c,d modulo 2^k: the lower coefficient c is read on L₀ and the halved upper coefficient b on L₁. Choose their least-residue representatives to obtain M₀; M₀ is in R since it has the required two mod-2 equalities. The missing marked comparison is exactly
```
       μ_k(M) = δ((M−M₀)/2^k).
```
The lattice residue and μ_k together identify M modulo 2^k R. Every μ_k occurs over every lattice residue in the image, since 2^k I⊂R. Thus two bits are both sufficient and necessary at each depth, not merely at k=1.

## Multiply without filling in any other unread digits

Given M=M₀+2^k X and N=N₀+2^k Y, compute the visible residue of M₀N₀ and let P₀ be its least-residue representative. Then the new two-bit mark is
```
 μ_k(MN) = δ((M₀N₀−P₀)/2^k) + δ(M₀Y+XN₀).
```
The first term is determined by the visible digits alone. In the second term arbitrary representatives X,Y with δ(X)=μ_k(M), δ(Y)=μ_k(N) suffice: R is a subring, so a difference in R disappears under δ after multiplication by either visible representative. The mixed term 2^k XY in the divided expression vanishes under δ since 2I⊂R. Likewise addition uses the visible sum carry and the ordinary addition of the two hidden bits. No other unused digits are needed for any number of compositions at that fixed precision.

In particular the common residue action on I/R can be read explicitly. If M₀ has a=d=s and b=c=t mod 2, left and right multiplication on δ=(α,β) both give (sα,sβ+tα): the marked nilpotent changes one relative coordinate using the other. This follows by multiplying the arrays and retaining the upper coefficient after division by 2. Thus the missing ideal is not two unrelated counters; one of its coordinates can feed the other under composition. This is a finite integral comparison dictionary for these signed-square matrices, not a construction of an absolute arithmetic surface.
