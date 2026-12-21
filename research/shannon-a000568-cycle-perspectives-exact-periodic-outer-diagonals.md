# Exactly n intrinsic perspectives after cycle-pointing: A000568 metagraph repair

The user's original 2 unlabelled tournaments at n=3 giving 4 rooted perspectives, and 4 at n=4 giving 12, is the first visible part of a precise counting law. The missing perspectives are not extra vertices: they are cyclic symmetry marks, with odd cycle lengths. This turns the [divisor-Dynkin recurrence](shannon-a000568-divisor-dynkin-recursion-low-digits-level11.md) into an actual orbit count of marked tournament objects.

## 1. Every unlabelled tournament has exactly n cycle perspectives

For T on n vertices, G=Aut(T), let C(G) be the set of cyclic permutations on subsets that occur as one full cycle of at least one g in G. Singletons count; a cycle is cyclically ordered, not merely its support. Mark an element c of C(G), identify marks under conjugation by G.

**The number of such marked perspectives on T is exactly n**, independent of |G|. Proof: let G_c be the centralizer of c as an ordered cycle, and K_c its pointwise support stabilizer in G. The restriction G_c -> rotations of the cycle is surjective because a witnessing g contains that cycle. For j=length(c), the permutations containing c form one K_c coset, so there are |G_c|/j witnesses. Count (g,vertex) by the cycle of g containing the vertex. Each c contributes j*(|G_c|/j)=|G_c|, hence each G-orbit of c contributes |G| by orbit-stabilizer. The total is n|G|, proving the perspective count. For tournaments G has odd order, hence all marks are odd cycles.

For each j define b(n,j) as the number of unlabelled tournaments with such a marked j-cycle. The same double count performed in labelled Burnside gives an **integer identity**
```
b(n,j) = sum_{lambda odd partition n} j*m_j*2^t/z_lambda;
sum_{j odd} b(n,j)=n*T(n).
```
This is the exact cycle-pointing refinement of the old rooted tiling counts, not an assertion that all historical tiling conventions coincide. For j=1 this is the ordinary rooted tournament count: append a root to T_(n-1) and quotient the binary adjacency word by the older automorphism group. Other j give the missing unrooted symmetry side.

```
n   b(n,1), b(n,3), b(n,5), ...
1   1
2   2
3   4, 2
4   12, 4
5   48, 8, 4
6   296, 32, 8
7   3040, 128, 16, 8
8   54256, 720, 48, 16
9   1716608, 6976, 192, 32, 16
10  97213472, 115680, 1280, 96, 32
11  9937755904, 3516800, 12544, 384, 64, 32
12  1849103423168, 196089600, 218560, 2368, 256, 64
```
At n=5 the rooted count is 48; 8 directed three-cycle marks and 4 five-cycle marks complete the 60 perspectives (12 unlabelled classes, five perspectives per class in the enlarged sense). The old 64-tiling and 10-node merged metagraph use a different quotient and cannot be equated by numerical proximity.

## 2. Every outer diagonal has an exact periodic clock

Let j be odd and r>=0 the number of vertices outside its marked cycle. Removing the marked cycle in the previous Burnside expression yields the exact normalized strip law
```
B_r(j)= b(j+r,j) / 2^((j-1)/2)
       = sum_{mu odd partition r} (2^t(mu)/z_mu) * 2^(sum_{l in mu} gcd(j,l)).
```
No j>r hypothesis is needed: multiplicity of other j-cycles cancels against the marked factor. For r=0,1,2,3 this reads respectively
```
B_0=1,
B_1=2,
B_2=4,
B_3=12 if 3 does not divide j, else 16.
```
B_r depends only on gcd(j,L_r), where L_r=lcm of all positive odd lengths <=r, and is monotone under divisibility of this gcd. Its exact least period on the odd-index progression j=2s+1 is L_r (with L0=L1=L2=1). To prove necessity, suppose a proper divisor of L_r were a period. Choose j odd divisible by L_r, then shift s by that divisor (j shifts by twice it). Some odd prime power d<=r dividing L_r is lost. Every gcd factor can only decrease; the partition (d,1,...,1) has a strictly smaller factor. All terms positive, hence no cancellation, contradiction. Since L_r is a period, the least one divides it, and so it cannot be smaller.

Even more, the strips at prime-power widths p^a<=R, odd p, jointly read gcd(j,L_R) exactly. At width d=p^a, all residual partitions other than (d) have smaller parts and their gcds are already known from the smaller prime-power strips. The remaining term is 2^((d-1)/2+gcd(j,d))/d, which reads the next prime-power valuation. Thus the outer diagonal is a recursive arithmetic clock: add width only when a new odd prime-power direction appears, and all intermediate widths can be read from the existing gcd register. This is a genuine 2-adic/ternary metagraph bridge, not an exact scalar recurrence in n alone.

## 3. Level-11 implication

At the level-11 Frobenius example on E[31], the cycle lengths 3,5,15 are precisely the primitive-width gates read by the odd outer strips. Factors phi(d) in the Dynkin decomposition price the corresponding cyclotomic directions. On E[11] at p=7 the ten-cycle kills fixed tournaments; doubling repairs it to five-cycles. Marked cycle counts thereby reveal which symmetry directions actually survive before passing to the same unmarked count. See the linked arithmetic diagram for exact numbers.
