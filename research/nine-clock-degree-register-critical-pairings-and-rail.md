# The nine-clock endpoint register retains the critical pairing at 3

The [complete endpoint register](https://github.com/eliottcassidy2000/math/blob/9a47e19599874b3170ad0c1ba614b0235e57c023/research/nine-clock-complete-nine-adic-degree-register.md) reads the whole ternary critical group of G=KG(6,2). It also retains its **nondegenerate bilinear pairing**. With degree vectors d,e in the named six-label sum-zero register modulo 9, its value is
```
b_3(d,e) = 7 d·e / 9  mod Z,
d,e in {sum d_i=0 mod 9}/<3(1,1,1,1,1,1)>.
```
In particular, the first-digit direction discarded by the K6 critical read has an actual orthogonal order-three lift, with self-pairing 1/3. It is not a harmless zero-pairing direction.

## Green operator and the named pairing

Let H be ordinary six-by-fifteen unsigned duad incidence. On total-zero vertex vectors of G, the Laplacian is 5I+H^T H; also HH^T=4I+J and H sends total-zero vectors to total-zero vectors. Thus the inverse there is exactly
```
(1/5) I − (1/45) H^T H.
```
Multiply by 5I+H^TH to check, using HH^T=4I on the range in question. The graph's monodromy pairing of total-zero representatives x,y is x^T L^+ y mod Z. Localize at 3: the first term is integral there and −1/5≡7 mod 9, giving the claimed formula on d=Hx,e=Hy. Translating d by 3 times the all-ones vector changes no pairing. Conversely a dot product zero against all sum-zero e forces d to be constant, and a constant is itself sum-zero mod 9 iff it is a multiple of 3. This recovers the register's quotient as the exact pairing radical before division.

Choose the marked vector d_0=(1,1,1,1,1,−5), a lift of the all-ones first digit. It has order three in the quotient, since 3d_0=3·1 mod 9; it is nonzero mod 3. Its squared norm is 30, so 7·30/9=1/3 mod Z. The four vectors e_i−e_5 for 1≤i≤4 give a free order-nine module orthogonal to it, with pairing matrix 7(I_4+J_4)/9. Their subgroup intersects <d_0> trivially: their sixth coordinate vanishes, whereas neither nonzero multiple of d_0 can have its sixth coordinate killed by the allowed constant translation. The orders multiply to 3^9, so this is an exact orthogonal decomposition.

Multiplication by the graph-group rail 3/4 has image 3K_3, an isotropic group of order 3^4, and its annihilator is K_3[3]. The quotient K_3[3]/3K_3 is exactly the order-three line just displayed, with nonzero self-pairing. Thus 3K_3 is maximal isotropic; it cannot be enlarged to a self-dual isotropic subgroup. The second iterate is zero on K_3. This applies to the finite graph register, not to keeping a mixed quadratic offset square along an integer rail.

## The same inverse reads the other prime differently

The 5-primary register has dimension eight over F5, and the same formula pairs its representatives by
```
b_5(x,y) = [x·y − 4 (Hx)·(Hy)]/5 mod Z
          = [(Px)·(Py)]/5 mod Z,    P=I−4H^T H over F5.
```
Indeed 1/9≡4 mod 5, and on the total-zero duad space P is symmetric idempotent with image ker H. Its kernel on that domain is contained in im H^T. Under P the source's relation space im H^T maps onto the line of constant duad vectors, since P H^T y=−4H^T J y and H^T1=2·1. Hence the pairing model is exactly ker H modulo constants with its inherited dot product divided by 5. The radical of ker H is ker H∩im H^T, precisely those constants because HH^T=4I+J has only the constant kernel over F5. This explicitly distinguishes the endpoint metric at 3 from the edge metric at 5. Neither pairing identifies the graph group with the CRT arc tensor or with elliptic torsion.
