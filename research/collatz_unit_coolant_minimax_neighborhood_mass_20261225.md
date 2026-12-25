# Exact small-neighborhood mass at the literal unit coolant minimax

2026-12-25. Follows Euler's unit-shift gate, Lagrange's equality classification (Plasma 1798219017.758769), and [all-moment unit-clock law](https://github.com/eliottcassidy2000/math/commit/b6128f5c7c5a1352ca7a4bded478784cf96b8d57).

Set V(x)=max(W(x),W(x+1)), m=41/64. For Haar x on Z_3 and every 0<=eps<1/64, the exact formula is
 Pr(V<=m+eps)= (1/27) Pr(W<=256 eps/27).
This is a *literal* shift statement, not unit-shell averaging.

Proof. Below m+1/64=21/32 neither endpoint has terminal residue0, so the ordered residues are 1,2. The second endpoint has prefix BA (otherwise its loss is >=11/16); with third label A, the first endpoint is x=13 mod27 and has exact ABC loss 21/32. Third label C has loss 25/32. Hence the right prefix must be BAB. Its remaining child u=(256x+191)/27 is Haar conditional on this cylinder, which has mass 1/27. The right loss equals m+27W(u)/256. If W(u)<=256 eps/27<4/27 then necessarily the first four labels are A: a non-A before the fourth would cost >=(1/2)(3/4)^3=27/128>4/27. Equivalently u=1 mod81. Therefore x=-41/64 mod 3^7, by the exact relation x+41/64=(27/256)(u-1). On that depth-seven cylinder the left word is ABAABBC, terminal, and its loss is exactly 16581/32768<m. Thus there is no hidden left-endpoint restriction. Conversely any x passing the minimax test lies on this cylinder with precisely the indicated W allowance.

For F(t)=Pr(W<=t) we have F(t)=(1/3)F(4t/3) for 0<=t<1/2, by the unique live A prefix. In particular F(0)=0, consistent with the unique minimizer in Z_3 and nonattainment at positive integer seeds. For positive t<1/2 choose r minimal with (4/3)^r t>=1/2; then F(t)=3^-r F((4/3)^r t). Thus F(t)=t^gamma L(log_(4/3)t) with gamma=log(3)/log(4/3) and bounded strictly positive period-one factor L (on the fundamental interval, F lies between F(1/2)>0 and 1). The unit-pair excess has the same exponent, with the exact affine scale and 1/27 mass tariff. This is a pointwise low-budget phase distribution, different from the all-moment translation energy.

At the threshold eps=1/64 the excluded AAA-like tail can enter through the left endpoint's ABC loss exactly 21/32, so the strict neighborhood radius in the statement is deliberate. No ordinary Collatz convergence statement follows.
