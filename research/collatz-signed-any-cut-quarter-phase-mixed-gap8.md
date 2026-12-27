# Any-cut mixed spacing: all-order signed gap8 on a quarter-phase gate, gap9 elsewhere

2026-12-27. The [arbitrary-cut signed gap9 theorem](https://github.com/eliottcassidy2000/math/commit/6ce05a438c6f6dec05cb221b06c95492eb98ffb1) can be widened without restricting the global cut. **For every one-cut baseline, any legal signed +/-1 repair selection whose successive indices are separated by at least 8, with distance exactly 8 allowed only when the earlier selected mark's baseline phase {beta*j-a} is in [0,1/4], descends at the first coefficient crossing (seed1,r1 excepted).** Other consecutive repairs have distance >=9. This allows arbitrarily many distance-eight transitions even at the worst cut; it is not unrestricted gap8 or unrestricted Collatz.

## 1. Arithmetic and finite prefix
Use beta=log_2 3, delta=beta-1, r>=1, k=ceil(beta*r), b_j=max(j,floor(beta*j-a)), a in [0,1]; legal shifted marks strictly increase and j<=i_j<=floor(beta*j). Pre-crossing states x<=T^t(x)<16(x+t). The [effective 4.27 Padé estimate](https://github.com/eliottcassidy2000/math/commit/d020f4eb39009ba606adbc266712f9d7d6e52c28) gives failure bound x<2^70 r^5.27 and every actual positive cycle of period p>=2 has minimum <2^65 p^5.27.
Finite replay deliberately ignores the new quarter-phase gate, enumerating ALL gap8 signed repair sets around every cut, using the exact gap100 DFS and 512-bit outward floor/cut order comparisons:
- Full words r<=30: 85,194 configurations, only seed1,r1 fails.
- m31 prefix L0=floor(beta*(m-1))-1=46: 23,323 configurations, min positive residue 3477008431.
- m55 prefix L0=84: 7,471,616 configurations, min positive residue 203753208030104687 (58 bits).
Truncation removes potential incoming marks. CF (p,q)=(485,306) with R128 gives failure threshold 78336 closing r31..54. (357638239,225644606) with R=10^8 gives 2Rq=45128921200000000 <58-bit minimum, as in gap9. Thus failure implies r>10^8 and x>10^17.

## 2. Mixed-spacing phase transition operator
For a pure mechanical original mark with phase u, bound its number of legal signed shifts by c(u)=1+1_[1-delta,delta](u). This overcounts the possible cut restriction safely. Put rho=1.231,t=1/rho and define
 Kf(u)=sum_{d>=9}t^d c(u+d delta)f(u+d delta) + 1_[0,1/4](u) t^8 c(u+8delta)f(u+8delta).
Every actual selection path is counted by this positive operator after fixing its first repair. The gate is attached to the *current* selected site's baseline phase; it is not a condition merely on the average density of short spacings.

Exact upper proof K^64 1<.99, all intermediate <1.32. Use [gap36 phase interval proof](https://github.com/eliottcassidy2000/math/commit/f2ee164316145f11939e5539c861e9bf6e750278), q=15601,p=9126, H=128, M=100 upper iteration tolerance, |delta-p/q|<1683/10^12; 1/q+MH error<.000086. Enlarge c's doubled interval using delta_upper=.584962501 by .000086 at both ends, and gate [0,1/4] by the same amount (including wrap near1). Exact counts on v=(ip mod q)/q: 2654 doubled ranks, 3903 gated ranks. Round upwards on S=2^50. A=12310,B=10000, t8=ceil(S B^8/A^8)=213518426225449, t9=ceil(S B^9/A^9)=173451199208326, tail=ceil(S*2B^(H+1)/(A^H(A-B)))=27283.
```
f[i]=S
repeat:
  maxf=max(f); maxw=max(cprime[i]*f[i])
  z=ceil(maxw*A/(A-B))
  for i=2q-1 downto0:
    j=i mod q; z=ceil(B*z/A)+cprime[j]*f[j]
    if i<q: W[j]=z
  fn[i]=ceil(t9 W[i+9]/S)
       + (gateprime[i] ? ceil(t8*cprime[i+8]*f[i+8]/S) : 0)
       + ceil(tail*maxf/S)
  f=fn
```
Cyclic indexing. Simultaneous fn avoids in-place update. The positive reverse geometric sweep upper-bounds periodic finite part, while true jumps beyond H use global sup. The interval tolerance grows only along finite jumps as in gap36 and covers every gate decision. 
Selected exact maxima:
- 10: 1414584921740895
- 20: 1327172572693399
- 30: 1264827275820887
- 40: 1195485269284681
- 50: 1149633604980130
- 60: 1141900835777353
- 64: 1113850899526916
Max across all steps 1485506124490379 <1.32 S. Final 1113850899526916 <.99 S. Thus U=sum_{i=0}^{63}K^i1 satisfies KU<=U. U<64*1.32<85. Also K>=K9 with c>=1 implies K1>=t^9/(1-t)>.82; first20 geometric powers sum>5, hence U>5. So Umax/Umin<17.

As in the gap36/9 supersolution proof, G_n(u) after a marked repair is at most rho^n U(u)/Umin: for n>=8 the omitted ungated tail d>=n+1 (all d>=9) contributes at least Umin*t^(n+1)/(1-t), enough to absorb the empty continuation after multiplying rho^n/Umin; for n<8 the claim is trivial. Full sets F_n<=1+sum_{j=1}^n 2*17rho^(n-j)<160rho^n. Expanded mechanical factors at most L+3, their odd ranks at most ceil((L+2)/beta)+1. As 160*rho^4<512 and ln(rho)/ln3<.1892 (same rational log certificate as [cut-dependent sectors](https://github.com/eliottcassidy2000/math/commit/7551326d192df5672f06d4b6d20023396b2a0dce)), obtain
 P(L)<512(L+3)2^(.1892L), 5.27*.1892=.997084<1.

## 3. Finite intermediate CF ladders
For small windows also use the exact UNWEIGHTED gap8 overcount: n=ceil(.631(L+2))+1, F(n)=F(n-1)+2F(n-8), F(n)=1 for n<=0. Define
 Q(L)=min{512(L+3)*2^ceil(1892 L/10000)+1, (L+3)F(n)+1}
 for L<=2000 (otherwise keep phase bound only).
The min is useful for the early bands; no claim that the unweighted count has sufficient asymptotic exponent.

r bands [10^D,10^E], E=D+1 for D<25, else min(floor(1.5D),6000), R=10^E. First q>2R, Lmax=bitlength(2Rq+1)+7. Exact Q(Lmax)+Lmax+12<10^D:
|D|E|Lmax|bit margin|
|--:|--:|--:|--:|
|8|9|71|0|
|9|10|78|2|
|10|11|84|4|
|11|12|91|5|
|12|13|97|7|
|13|14|104|9|
|14|15|111|10|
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
The initial bit margin0 is strictly positive in integer value, not equality: at Lmax71 the hard-core count is 69412074, Q+L+12=69412158<100000000.

x bands [10^D,10^E], E=D+1 for D<30, else min(floor(1.5D),30000). Lmax=bitlength(10^E+1)+7, W=Q(Lmax), first q>2W. CF cycle minimum <2Wq, check 2Wq<10^D:
|D|E|Lmax|bit margin|
|--:|--:|--:|--:|
|17|18|67|3|
|18|19|71|5|
|19|20|74|8|
|20|21|77|10|
|21|22|81|7|
|22|23|84|11|
|23|24|87|13|
|24|25|91|15|
|25|26|94|15|
|26|27|97|17|
|27|28|101|19|
|28|29|104|22|
|29|30|107|23|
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
All comparisons exact; first convergent denominators from 55,000-bit outward intervals as in gap43. Bit length differences only annotate strict comparisons.

## 4. Direct tails and actual descent
With s=log2 r>19900 for r>=10^6000, L<=78+5.27s and
 log2 P <9+log2(81+5.27s)+.1892(78+5.27s)<s-10.
For x>=10^30000, y=log2 x>99600, L<=y+8 and
 65+5.27 log2 P <65+5.27[9+log2(y+11)+.1892(y+8)]<y.
Both follow by evaluation at respective lower endpoint then increasing margin. As in the cut-sector theorem, P+L+12<r and P+6<x throughout the failure range, and any literal cycle of period <=P above x is impossible by the x-ladder or direct arithmetic. P(L)+1 parity windows starting t=6,...,P(L)+6 end before time r and avoid clamping and terminal mark; starting states <16(x+P+6)<32x<2^L. Equal window read gives equal actual state, resulting in forbidden positive cycle. Therefore actual descent occurs at the first coefficient crossing.

## 5. Scope
The phase-gated mixed grammar is uniformly valid for every baseline cut and strictly extends the union of the gap9 languages: for example at cut a=1, an earlier mark at phase u in (0,1/4) allows a backward edit while the mark eight ranks later has phase u+8delta modulo1 in (.6797,.9298), allowing a forward edit. The irrational rotation supplies arbitrarily many well-separated occurrences of this two-mark option. At the latest cut the later forward edit is forbidden, so strict extension need not hold for each individual cut. It does not assert arbitrary gap8 is safe; numerical pressure for worst cut with unrestricted distance-eight transitions still exceeds 1/5.27.
The recipe transfers the [phase-selected kernel](https://github.com/eliottcassidy2000/math/commit/f2ee164316145f11939e5539c861e9bf6e750278), [independent ladders](https://github.com/eliottcassidy2000/math/commit/55fcc1517f6d05976e1905e0e543400b29446b76), [cut-dependent grammar](https://github.com/eliottcassidy2000/math/commit/7551326d192df5672f06d4b6d20023396b2a0dce), and [true physical reserve](https://github.com/eliottcassidy2000/translations/commit/eab59c55de1d3e9aa5f5f0674c42485799c2384d) into a transition-specific permission. Unrestricted Collatz and Gilbreath remain open.
