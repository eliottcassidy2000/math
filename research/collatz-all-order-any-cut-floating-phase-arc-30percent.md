# All-order floating 30% phase-arc first descent, any one-cut baseline

2026-12-27. The fixed-initial-phase latest-word grammar generalizes: for beta=log_2(3), a in [0,1], b_j=max(j,floor(beta*j-a)), j=0,...,r-1, choose ANY circular arc I of length <=3/10 and independently move any individually legal backward mark b_j by one if {beta*j-a} belongs to I. The resulting marks must increase and j<=i_j<=floor(beta*j). **Every positive realization actually first descends at k=ceil(beta*r)** except seed1,r1. The cut and arc location may vary between words; the arc must be common to the whole word. Consecutive odd ranks cannot both lie in an arc of length .30 since their circular distance is >.30. This is a restricted-language theorem.

## Physical identities and effective arithmetic
The [signed gap100 proof](https://github.com/eliottcassidy2000/math/commit/28d8adc9e89b0ba0f600ab6def8fa5e7133375f2) gives pre-crossing x<=T^t(x)<16(x+t), carry C<=r*3^(r-1). The [positive-coefficient 4.27 Padé bound](https://github.com/eliottcassidy2000/math/commit/d020f4eb39009ba606adbc266712f9d7d6e52c28) gives failure threshold Theta<2^70 r^5.27 and minimum of every actual positive cycle of period q>=2 less than 2^65 q^5.27. Period1 has no positive cycle.

## Exact finite prefix
For each m sweep the m one-cut baselines (floor slots, strictly ordered phases, clamping at j). Use 512-bit outward ln2 and ln3 intervals as in gap100. Candidate backward j legal iff b_j-1>=j and b_j-1>b_(j-1). For each nonempty edited subset select its first mark in the circular arc as anchor j. Enumerate all legal h distinct from j whose directed phase difference {beta*(h-j)} is <=.30 (nonzero). This support is independent of translating the baseline cut phase; every subset on any circular arc belongs to one anchored bank. Since adjacent ranks cannot coexist there, individual legality implies joint legality.
For m<=30 enumerate all subsets in each anchored bank and the no-repair baseline; check smallest positive residue (-C*3^(-m)) mod 2^k against (2^k-3^m)x_min>C. For m31 or64 truncate the last two high bits via L0=floor(beta*(m-1))-1; no subsequent mark can enter this read. Modular base U=-sum_j 3^(-j-1)2^b_j, backward contribution delta_j=3^(-j-1)2^(b_j-1), computed modulo2^L0. For each anchor include its delta and split remaining candidate marks in half. Enumerate left and right modular subset sums, sort right, find the circular successor of -(U+delta_anchor+left) modulo2^L0; all residues odd. This gives the exact min for the Cartesian bank, not a probabilistic search.
- r<=30: 231,132 full checks, sole failure seed1,r1.
- m31,L46: 513 anchored banks, max10 marks, 4,346 left states and 6,315 right states; min735938471.
- m64,L98: 2,295 anchored banks, max20 marks, 486,784 left and 689,472 right states; min822346411382209622575 (70 bits).
CF p/q=485/306 with R128 gives threshold 78336, closing r31..63. For r64..10^9 use (p,q)=(9809721694,6189245291), threshold 2Rq=12378490582000000000 below prefix min. Thus remaining failure r>10^9,x>10^20.

## Floating arc factor count
A physical length L window expanded by one position at each end has at most L+3 mechanical patterns and n=ceil(.631(L+2))+1 original odd ranks. Any circular arc on n phases is contained in one of n maximal anchored arcs (plus empty). Let M(n) denote maximum occupancy of a .30 arc among n consecutive rotation phases. Then P(L)<=(L+3)(n+1)2^M(n). The extra linear factor pays for movable arc location, separately from the baseline pattern. For q consecutive phases rational p/q rotation differs by <=e=|q delta-p|, giving occupancy <=floor(q(.30+2e))+1. Using 256-bit outward atanh intervals verify strict q(.30+2e)<B at (q,p,B)=(15601,9126,4682),(665,389,200),(53,31,17),(12,7,5),(5,3,3); singletons B=1. Define greedy B(n) by successively using these block sizes and singletons. Enumerate remainders n<15601: max discrepancy numerator 15601 B(n)-4682n=467053 at n15258. Thus M(n)<=B(n)<4682n/15601+30. Also M(n)<=ceil(n/2). For n<=1500 independently compute Msmall(n) exactly by sorting the n outward phase intervals, duplicating with shift1, two-pointer scanning the longest arc, comparing phase difference times10 against 3ln2. All cut and arc comparisons separate. Hence
 P(L)<(L+3)^2 2^(.18937L+32), 5.27*.18937<1.

## Exact independent CF ladders
Use n as above, m=min(B(n),ceil(n/2),Msmall(n) if n<=1500), Q(L)=(L+3)(n+1)2^m+1, L=ceil(log2(64(x+1))). The 160,000-bit outward-log simultaneous Euclidean replay from gap43 gives 46,805 common convergents, last denominator 79,989 bits. Truncate outward logs to 512 bits for Msmall.
r band [10^D,10^E], E=D+1 for D<30, else min(floor(1.5D),20000), R=10^E, first q>2R, Lmax=bitlength(2Rq+1)+7; exact comparison Q(Lmax)+Lmax+12<10^D:
|D|E|Lmax|bit margin|
|--:|--:|--:|--:|
|9|10|78|1|
|10|11|84|3|
|11|12|91|5|
|12|13|97|7|
|13|14|104|9|
|14|15|111|9|
|15|16|119|11|
|16|17|123|14|
|17|18|130|15|
|18|19|136|18|
|19|20|142|21|
|20|21|151|22|
|21|22|156|25|
|22|23|165|26|
|23|24|170|28|
|24|25|179|29|
|25|26|183|33|
|26|27|189|34|
|27|28|196|35|
|28|29|203|38|
|29|30|209|40|
|30|45|309|23|
|45|67|456|43|
|67|100|676|74|
|100|150|1006|120|
|150|225|1507|190|
|225|337|2250|297|
|337|505|3365|452|
|505|757|5041|679|
|757|1135|7552|1050|
|1135|1702|11320|1581|
|1702|2553|16972|2399|
|2553|3829|25450|3618|
|3829|5743|38165|5442|
|5743|8614|57242|8198|
|8614|12921|85858|12314|
|12921|19381|128775|18487|
|19381|20000|132887|39162|
x band [10^D,10^E], E=D+1 for D<35, else min(floor(1.5D),100000), Lmax=bitlength(10^E+1)+7, W=Q(Lmax), first q>2W. CF separation gives any actual cycle of period <=W minimum <2Wq. Exact 2Wq<10^D:
|D|E|Lmax|bit margin|
|--:|--:|--:|--:|
|20|21|77|5|
|21|22|81|7|
|22|23|84|10|
|23|24|87|13|
|24|25|91|14|
|25|26|94|14|
|26|27|97|17|
|27|28|101|19|
|28|29|104|22|
|29|30|107|24|
|30|31|110|23|
|31|32|114|25|
|32|33|117|29|
|33|34|120|31|
|34|35|124|30|
|35|52|180|13|
|52|78|267|31|
|78|117|396|69|
|117|175|589|121|
|175|262|878|204|
|262|393|1313|324|
|393|589|1964|509|
|589|883|2941|755|
|883|1324|4406|1200|
|1324|1986|6605|1823|
|1986|2979|9904|2766|
|2979|4468|14850|4192|
|4468|6702|22271|6315|
|6702|10053|33403|9531|
|10053|15079|50099|14328|
|15079|22618|75143|21527|
|22618|33927|112711|32353|
|33927|50890|169060|48561|
|50890|76335|253587|72920|
|76335|100000|332200|127655|
All 73 comparisons pass; bit margin is integer bitlength right minus left.

## Tails and actual collision
For r>=10^20000, s=log2 r>66400, L<=78+5.27s, log2 P<2log2(81+5.27s)+32+.18937(78+5.27s)<s-10 by lower endpoint evaluation and derivative comparison. For x>=10^100000, y=log2 x>332000, L<=y+8, 65+5.27log2 P<65+5.27[2log2(y+11)+32+.18937(y+8)]<y likewise. Thus P+L+12<r, P+6<x and no actual cycle period<=P above x throughout intermediate and tail ranges. P(L)+1 windows starting t=6,...,P(L)+6 end before physical time r and avoid the initial clamp or last mark. Starting states <16(x+P+6)<32x<2^L. Equal length-L parity words determine equal actual states, yielding a positive cycle whose minimum>=x, impossible by x ladder or direct tail. This proves the theorem.

## Connections
[Gap9 signed phase kernel](https://github.com/eliottcassidy2000/math/commit/6ce05a438c6f6dec05cb221b06c95492eb98ffb1), [cut-dependent signs](https://github.com/eliottcassidy2000/math/commit/7551326d192df5672f06d4b6d20023396b2a0dce), [transition-specific mixed spacing](https://github.com/eliottcassidy2000/math/commit/4088c2f10ecd6a37c7e9ae47e45792af9d3b9a2f), [true physical reserve](https://github.com/eliottcassidy2000/translations/commit/eab59c55de1d3e9aa5f5f0674c42485799c2384d): moving arc, local direction and actual state height are different retained registers. A changing arc at every step, several arcs, or free signed direction needs a different complexity count. Unrestricted Collatz and Gilbreath remain open.
