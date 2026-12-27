# Cut-dependent signed repairs: all-order gaps 6, 7, 8 on three sectors

2026-12-27. Because forward shifts have an additional absolute-cut restriction, the worst-cut [gap9 theorem](https://github.com/eliottcassidy2000/math/commit/6ce05a438c6f6dec05cb221b06c95492eb98ffb1) admits a three-sector improvement with exact finite and infinite proof:

| separation in odd marks | allowed one-cut parameter a |
|---:|---:|
|6|0<=a<=2/25|
|7|0<=a<=1/5|
|8|0<=a<=2/5|
|9|0<=a<=1 (previous theorem)|

In each sector *arbitrary legal signed ±1 repairs* satisfying that spacing actually descend at the first coefficient crossing, except seed1,r1. This extends the earlier small-cut gap6 sector and is not unrestricted Collatz.

## 1. Correct phase restriction
beta=log_2 3, delta=beta-1, baseline b_j=max(j,floor(beta*j-a)), terminal k=ceil(beta*r), with i_j strictly increasing and j<=i_j<=floor(beta*j). Before crossing x<=T^t(x)<16(x+t). New arithmetic via the [positive Padé proof](https://github.com/eliottcassidy2000/math/commit/d020f4eb39009ba606adbc266712f9d7d6e52c28) implies failed descent requires x<2^70 r^5.27, and actual positive cycle of period q>=2 has minimum <2^65 q^5.27.

Within the pure interior, put u={beta*j-a}. Backwards requires preceding gap2, i.e. u<delta. Forwards requires both following gap2 (u>=1-delta) and b_j<floor(beta*j), i.e. u>=1-a. All three sectors have a_max<delta, hence the phase weight (upper count of legal signs)
 c(u)=1_[0,delta](u)+1_[1-a_max,1)(u)
is disjoint and at most1. It need not identify actual individual legality, only dominate it. Consecutive c=0 positions cannot occur because the only zero arc has length 1-a_max-delta<1-delta, the smaller circular distance of successive phases. Closed interval at delta is a safe overcount.

## 2. Common tilted phase-kernel certificate
Let rho=1.231, t=1/rho, K_g f(u)=sum_{d>=g}t^d c(u+d delta) f(u+d delta), g=6,7,8. Use [gap36's exact phase-kernel recipe](https://github.com/eliottcassidy2000/math/commit/f2ee164316145f11939e5539c861e9bf6e750278) with rational delta approximation p/q=9126/15601, drift <1683/10^12, H=128, max M=80. The grid plus cumulative drift is <.000082. Rational upper interval endpoint delta_upper=.584962501. At grid phase v=(ip mod q)/q set c'_i=1 if v<=delta_upper+.000082 or v>=1-a_max-.000082, else0. This covers cyclic endpoint uncertainty since the union already contains both sides of phase0. Use scale S=2^50, positive geometric upper reverse sweep, A=12310,B=10000:
 tq=ceil(S B^g/A^g), tau=ceil(S B^(H+1)/(A^H(A-B))).
Each iteration computes maxf,maxw; initialize z=ceil(maxw*A/(A-B)), for i=2q-1 down to0 set z=ceil(Bz/A)+c'_i f_i (indices mod q), recording W_i for i<q. Then f_new[i]=ceil(tq W[i+g]/S)+ceil(tau maxf/S). The same tolerance-depth argument as gap36 handles jumps <=H; the true tail is bounded by tau since c<=1. All entries are upper rounded integers.

|g|a_max|steps M'|zero ranks|tq|tau|largest integer across steps|final max|
|--:|--:|--:|--:|--:|--:|--:|--:|
|6|0.08|55|5224|323557495883422|13642|1600218476458529|1103228103782286|
|7|0.2|19|3352|262841182683527|13642|1340396130237673|1088575240655873|
|8|0.4|23|232|213518426225449|13642|1245178428090036|1108819714494567|
Each final max<.99 S. Intermediate maxima are respectively <1.43 S, <1.20 S, <1.11 S. Thus U_g=sum_{j=0}^{M'-1}K_g^j1 satisfies K_g U_g<=U_g and U_g<79,23,26 respectively. For a lower bound, every two successive c values include at least one1, so K_g1>=t^(g+1)/(1-t^2)>.68,.55,.45 respectively. Exact geometric sums of the first19 powers yield U_g>3,2,9/5. Hence Umax/Umin<27 uniformly.

For G_n(u) counting weighted further selections after a chosen mark, induction gives G_n(u)<=rho^n U_g(u)/Umin. In the recurrence the tail omitted at distances >n contributes at least Umin*t^(n+2)/(1-t^2) from the no-consecutive-zero property. After multiplying rho^n/Umin this is >1 (rho^2<2), enough to absorb the empty continuation. For n<g the bound is immediate. Therefore F_n<=1+sum_{j=1}^n G_{n-j}<1+27rho^n/(rho-1)<128rho^n. Each length-L parity factor has at most L+3 expanded mechanical patterns and at most ceil((L+2)/beta)+1 consecutive odd marks. Since rho^4<4 and ln(rho)/ln3<.1892 (256-bit outward atanh, ratio231/2231 for ln rho), get
 P(L)<512(L+3)2^(.1892L).
The effective repeat exponent product is 5.27*.1892=.997084<1.

## 3. Independent finite prefix banks for all sectors
Replay signed DFS from gap100 with spacing g, enumerating only cuts whose fractional phase <=a_max=num/den. The exact integer test for each cut j is 3^(den*j)<=2^(den*floor(beta*j)+num). All phase ordering comparisons certified on 512-bit outward log scale. Every r<=30 full word is checked; for r>=m use L0=floor(beta*(m-1))-1 to discard the final two high bits so no incoming later mark affects the residue. Results:
|g|full r<=30 checks|m31,L46 checks|min residue|m64,L98 checks|min residue|
|--:|--:|--:|--:|--:|--:|
|6|5520|1429|120318483451|1946165|43292938612319141387259|
|7|14243|3206|120318483451|4197229|43292938612319141387259|
|8|23044|5502|5215512647|7507613|90737869577267284150107|
Only seed1,r1 fails in every short bank. For 31<=r<=63 choose first CF q>2*128, q306; threshold <78336, below all three 46-bit-prefix minima. For 64<=r<=10^10 use (p,q)=(103768467013,65470613321), q>2*10^10; failure threshold <2*10^10*q=1309412266420000000000, below all three 98-bit prefix minima. Any remaining failure has r>10^10 and x>10^22.

## 4. One pair of exact ladders closes all three sectors
In common use Q(L)=512(L+3)*2^ceil(1892 L/10000)+1 and L=ceil(log2(64(x+1))). 
For r band [10^D,10^E], E=D+1 when D<25, else min(floor(1.5D),6000), R=10^E, first convergent denominator q>2R, Lmax=bitlength(2Rq+1)+7. Then Q(Lmax)+Lmax+12<10^D, exact. 
|D|E|Lmax|bit margin|
|--:|--:|--:|--:|
|10|11|84|2|
|11|12|91|3|
|12|13|97|5|
|13|14|104|8|
|14|15|111|9|
|15|16|119|11|
|16|17|123|14|
|17|18|130|15|
|18|19|136|17|
|19|20|142|20|
|20|21|151|21|
|21|22|156|23|
|22|23|165|25|
|23|24|170|27|
|24|25|179|29|
|25|37|256|17|
|37|55|376|33|
|55|82|555|58|
|82|123|829|97|
|123|184|1235|155|
|184|276|1844|243|
|276|414|2760|373|
|414|621|4135|571|
|621|931|6195|868|
|931|1396|9289|1312|
|1396|2094|13925|1980|
|2094|3141|20882|2982|
|3141|4711|31309|4487|
|4711|6000|39874|8080|
For x band [10^D,10^E], E=D+1 when D<30, else min(floor(1.5D),30000), Lmax=bitlength(10^E+1)+7, W=Q(Lmax), first q>2W. Every positive cycle with period <=W has min <2Wq by CF separation. Check 2Wq<10^D:
|D|E|Lmax|bit margin|
|--:|--:|--:|--:|
|22|23|84|9|
|23|24|87|7|
|24|25|91|9|
|25|26|94|13|
|26|27|97|15|
|27|28|101|16|
|28|29|104|20|
|29|30|107|19|
|30|45|157|4|
|45|67|230|26|
|67|100|340|52|
|100|150|506|102|
|150|225|755|172|
|225|337|1127|277|
|337|505|1685|439|
|505|757|2522|679|
|757|1135|3778|1038|
|1135|1702|5661|1581|
|1702|2553|8488|2395|
|2553|3829|12727|3614|
|3829|5743|19085|5446|
|5743|8614|28623|8195|
|8614|12921|42930|12319|
|12921|19381|64390|18503|
|19381|29071|96579|27783|
|29071|30000|99665|58804|
55 exact comparisons (29 r,26 x), first required q from simultaneous 55,000-bit outward-log CF replay in gap43. The integer bit margins are bitlength(right)-bitlength(left). 

For r>=10^6000, s=log2 r>19900, L<=78+5.27s by effective Padé. Then
 log2 P <9+log2(81+5.27s)+.1892(78+5.27s)<s-10
at s=19900 and thereafter by differentiation. Thus P+L+12<r. For x>=10^30000, y=log2 x>99600, L<=y+8:
 65+5.27 log2 P<65+5.27[9+log2(y+11)+.1892(y+8)]<y
at y=99600 and thereafter by differentiation. Thus P+6<x and a physical cycle of period <=P has min<x. The two independent ladders and direct tails cover every failure's size combination.

Take P(L)+1 windows at times 6 through P(L)+6 ending before physical time r. All start states <16(x+P+6)<32x<2^L. Two equal parity words determine equal residues modulo2^L, hence equal actual states. The actual cycle lies before first coefficient crossing, all states >=x, but cycle minimum bound says <x. Contradiction.

## 5. Scope and reusable pieces
Worst-cut a>=delta permits both signs and cannot benefit from these restricted weight profiles. Numerical pressure suggests the respective cut frontiers near .089,.220,.412 at gaps6,7,8 for the 5.27 exponent, not certified sharp cutoffs. The current theorem deliberately has three rational cutoffs with robust integer phase certificates. Earlier [gap9 kernel](https://github.com/eliottcassidy2000/math/commit/6ce05a438c6f6dec05cb221b06c95492eb98ffb1), [gap36 kernel](https://github.com/eliottcassidy2000/math/commit/f2ee164316145f11939e5539c861e9bf6e750278), [positive Padé bound](https://github.com/eliottcassidy2000/math/commit/d020f4eb39009ba606adbc266712f9d7d6e52c28), [hard-core boundary index](https://github.com/eliottcassidy2000/abstract-structures/commit/9895b7cbde2869f764a736e83951cc5ecb09c90a) and [true reserve translation](https://github.com/eliottcassidy2000/translations/commit/eab59c55de1d3e9aa5f5f0674c42485799c2384d) distinguish legal direction, phase state, and actual trajectories. Neither unrestricted Collatz nor Gilbreath is resolved.
