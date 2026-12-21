# The eventual runner-up of the disconnected crown depends on parity

The [all-palette maximum](https://github.com/eliottcassidy2000/math/blob/4cf3e58b8d183ac3666739ca72ea77f38dcfa144/research/gilbreath-crown-both-disconnected-full-palette-frontier.md) and [equality classification](https://github.com/eliottcassidy2000/math/blob/c8eb58cbeef72dfe1be95a952d838e1c7d787e0f/research/nemenyi-gilbreath-crown-disconnected-equality-rigidity.md) leave a different question: what is the next strictly smaller rank product? For fixed m≥4, 3≤q≤m, let Q=q−2, L=K−2(q−1), T(x)=binom(x+m−1,m−1). For all sufficiently large L (with m,q fixed), the exact runner-up is:
```
L=2h+1, any q:   T(h)(T(h+1)+Q)
L=2h,   q=3:     T(h+1)(T(h−1)+1)
L=2h,   q≥4:     T(h)(T(h)+1).
```
The odd winner for second place merely swaps the free-width allocation. At even L and q≥4, the runner-up is structurally different: it uses **q−2 pure guards and two live components on the other shore**, instead of one pure guard and q−1 live components. In particular the gap from the maximum on even L is (q−3)T(h) for q≥4.

## 1. All full-width boards, not just the maximum

Let N be the total component count. Full width W_A+W_B=L forces N=q+1 by the palette charge bound. Each color is a star and a nonmonochromatic repeated center would incur positive extra charge. Consequently all repeated colors are centered at monochromatic vertices on a single shore. Let a count these vertices and s count components on the opposite shore. Distinct signatures and q=N−1 imply that the first shore has precisely one nonmonochromatic component and q=a+s, as in the capacity proof.

The monochromatic stars have a(s−1) omitted edges in a proper spanning tree (each star contributes precisely one tree edge). Their unused leaf coordinates are distinct and cost at least a(s−1). The available charge is just q−2; thus (a−1)(s−2)≤0 and either a=1 or s=2. In either case a(s−1)=q−2, exhausting the entire charge, so every tree edge is tight and there are no other nonzero unused coordinates. The tree can choose any one leaf of each monochromatic star independently while keeping all s edges at the nonmonochromatic center. Rotating those choices forces the following complete description: with guard colors A_j and other colors B_i, the lower corners on the first shore are the pure Ke_A_j and the main corner with B_i=v_i+a+1. The opposite shore has s corners with all A_j=1 and one B_i=K−v_i−a. Again w+Σv_i=L, with w the main width. For this full-width description the v_i need not be concentrated.

Conversely these supports are closed. On the right, opposition to every pure guard forces all A_j≥1; opposition to the main component requires meeting one of the B_i bounds. On the left, a candidate that is not a pure guard cannot oppose any right component via an A_j (minimum A_j is one); it therefore has to meet every main B_i threshold. The opposing B_i lower bounds of any two right components sum to at least K+2: their sum is 2K−v_i−v_j−2a and K−Σv_i≥s(a+1)≥2a+2. The first shore components are separated as well since the main corner occupies at least 2(a+1) units in the B colors and distinct pure guards have distance K. Thus the components are indeed disconnected.

The hidden ranks are T(w) and Σ_i T(v_i), integrally. The a pure-point indicators are individual marginal functions. After subtracting them on the first shore, any supported marginal function vanishes on two different B_i=0 faces, hence is zero by the marginal-face lemma of the linked capacity proof. On the right a≥2 gives two different A_j=0 faces, proving the same. For a=1 the published right-face and cap proof applies. This works in every characteristic. For fixed v=Σv_i, concentrating positive width in one component gives T(v)+s−1.

## 2. Why no smaller-width board overtakes the displayed runner-up

Let d=m−1≥3. With at least one unit of width slack, use ordinary component sizes to bound ranks by T(w)+O(L) and T(v)+O(L), w+v≤L−1 (N≤L+q+1). Uniformly over such boards the product is at most
```
T(ceil((L−1)/2)) T(floor((L−1)/2)) + O(L^(d+1)).
```
The binomial ratios strictly decrease, so the pure product bound is balanced. The loss versus the pure product at L is Θ(L^(2d−1)); since d+1<2d−1, slack is too costly. Within the full-width classification, a split w or v outside [L/4,3L/4] loses Θ(L^(2d)) relative to the pure balanced product, by the leading monomial. Within that window, two or more positive v_i force Σ_i T(v_i)≤T(v−1)+T(1)+s−2 by convexity. This loses Θ(L^(d−1)) on that shore and Θ(L^(2d−1)) in the product. Thus both classes lie strictly below the candidates for all sufficiently large L.

## 3. Exact ordering among the remaining candidates

For a=1 write F_Q(w,v)=T(w)(T(v)+Q). The cited split interlacing (strict once v≥2) ranks the splits with v≤w by proximity to balance in the central window. At every asymmetric split the larger orientation is w>v, since that puts the bonus against the larger T. The discarded v=0,1 or other far splits cannot compete for large L. For even L, the best strict alternative is F_Q(h+1,h−1). Its gap from F_Q(h,h) is Θ(h^(2d−2)): the pure-product ratio is 1−d/((h+1)(h+d)), and the bonus difference is O(h^(d−1)). For q=3 there is no other full-width shape, proving the even q=3 case. For q≥4 the second shape a=Q, s=2 attains F_1(h,h); this is its maximum for large L by the same split law. It loses only (Q−1)T(h)=Θ(h^d), so d≥3 makes it strictly better than the best displaced split.

For odd L, swapping the maximizing split (h+1,h) gives F_Q(h,h+1), losing Q(T(h+1)−T(h))=Θ(h^(d−1)). A further shift to (h+2,h−1) loses Θ(h^(2d−2)) from the pure product, since the corresponding ratio is 1−2d/((h+2)(h+d)). No further split is better. If q≥4, the best two-live-component shape F_1(h+1,h) loses (Q−1)T(h+1)=Θ(h^d), also more than the swap. This proves the odd case.

The two-shore parity and the number of unseen guard directions jointly decide the near-extremal shape. This is an eventual statement at fixed palette, with no claim about a uniform first width, prime-gap realization or Gilbreath's infinite wall.
