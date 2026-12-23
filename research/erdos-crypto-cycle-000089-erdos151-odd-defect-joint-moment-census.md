# Erdős #151: all sharp 4k+3 selector fibre distributions by joint star/block moments

Cycle 156/223, 000089 opening title only, independent graph combinatorics. Complete the parity complement of [087](https://github.com/eliottcassidy2000/math/commit/d31b586229d8f5f97f04e1a680480d822cf03c79) and extend [088](https://github.com/eliottcassidy2000/math/commit/4973b426fd0a84e9fae44ba1aca4200743350d0c). For every n=4k+3>=7 the distribution of sharp normalized selector fibre sizes is now exactly computable via degree-histogram recursion and two-dimensional binomial inversion.

Normalize a graph to its unique high degree vertex (degree d+1, other degrees d=(n-1)/2). Let a count its actual individually neutral star edges, b count discordant blocks. M_(s,j) counts such graphs with s marked leaves of the star and j marked discordant blocks, without requiring that others are absent. Set l=k-j, r=4l+3, t=2l+1, x=2l+2-s, y=2l. Let R(x,y) count graphs on specified disjoint sets of x and y vertices with degrees 2l on the first set and x-1 on second. Then
    M_(s,j)= [n!/(24^j j! r!)] 12^j 2^binom(j,2)
      * r * binom(r-1,s) * binom(r-s-1,x) * R(x,y)
      * [binom(r-s-1,t-1)+binom(r-s-1,t-s)]^j.
Out-of-range choices vanish. Empty degree bank has count1; a negative required degree on any nonempty group is impossible.

Why: marked P4 blocks, pairwise cross checkerboards, and residual degree profile identical to previous derivation. Choose the high residual center, s leaf names, then divide all remaining vertices into X (red to center) and Y (blue to center). Each marked leaf is red to center and all Y, blue to other leaves and X by neutrality. The given sizes force X/Y internal degree requirements as stated. For each P4 block, exactly t residual vertices must choose its red-diagonal pair in red. If center chooses it, all s leaves must choose opposite, so t-1 among other residuals are selected. If center chooses blue-diagonal, all s leaves select red-diagonal, so t-s others selected. This gives independent bracket factor. Conversely these choices force every marked neutral edge and block, with no exclusion of additional ones, so count exactly.

Let N_(a,b) count high-normalized states with actual a neutral edges and b blocks. Then two-dimensional inversion:
    N_(a,b)=sum_(s>=a,j>=b)(-1)^(s-a+j-b) binom(s,a)binom(j,b) M_(s,j).
The orbit fibre is not simply (a+1)2^b at an arbitrary state: only maximum-flippability centers of the star graph K_(1,A) have a=A. At A>=2, each cube component has one such center and A leaves with actual a=1. Thus bank counts with maximum star A are:
    B_(A,b)=N_(A,b)/2^b for A=0 or A>=2,
    B_(1,b)=[N_(1,b)-sum_(A>=2) A*N_(A,b)]/2^(b+1).
These are exact integers; bank fibre size is (A+1)2^b. This important subtraction prevents confusing a noncentral state with an independent one-edge component.

Exact results (labeled banks by normalized fibre size):
- n=7: selectors 5670; banks 2520; histogram 1:1890, 6:630.
- n=11: selectors 118011524400; banks 110625669000; histogram 1:103888253700, 2:6220783800, 3:444698100, 4:48232800, 6:19958400, 8:2494800, 12:1247400.
- n=15: selectors 62502775867578299853600; banks 62124122324657356563600; histogram 1:61748358257050365700800, 2:372894081503329386000, 3:2851588970552322000, 4:17870996507364000, 5:2232304074000, 6:507245071132800, 8:14602363776000, 12:1961511552000, 16:81729648000, 24:13621608000.
- n=19: selectors 1148839371699138731922477523974624006000; banks 1148218342989528692689945907383544931000; histogram 1:1147597748556108777186791432422356935100, 2:620160250788879379868779396696389600, 3:434089304808229811782790278229700, 4:93207968518227029264563365600, 5:3990077029156706573085000, 6:114106888316965162745926800, 7:675952772695200, 8:160860736655836753536000, 10:17137316691855360000, 12:1519080413488878240000, 16:12307696461156096000, 24:628499685445632000, 32:8869955238144000, 48:633568231296000.

Replay R by standard highest remaining degree recursion: group other degrees, choose required number from each class weighted by binomial counts; decrement chosen, memoize resulting sorted nonzero degrees. Evaluate M for j=0..k, s=0..2k+2 with s<=2(k-j)+2; then invert and check all B nonnegative integral and sum_(A,b)(A+1)2^b B=M_(0,0). Direct previous K7 all-mask census gives 5670 selectors, 2520 banks, only 1890 singleton and 630 six-state bank, exactly matching independent calculation. At n11, full seven-size distribution computed without enumerating 118 billion normalized states.

Three archive roots: [joint factorial collision moments and pulse inversion](https://github.com/eliottcassidy2000/math/commit/dd3f3f26eacf1aa8ca5083ecee1dab536777be82), [Hardy defect-star tournament tilings](https://github.com/eliottcassidy2000/math/commit/cf7b66362a8c6c777d97b7858994147bb4f50b85), [Hoffman-Singleton four-star integer defect](https://github.com/eliottcassidy2000/math/commit/18d2a0baa9491e07d8a54d87d029959e43679a90). Exact joint moments distinguish one marked defect from several independent four-blocks. This completes the full fibre-size distribution for both odd congruence classes at minimum mono count (with affine n9 exception); it does not prove #151 for arbitrary clique palettes.
