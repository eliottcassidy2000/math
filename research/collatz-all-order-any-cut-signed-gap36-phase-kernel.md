# All-order arbitrary signed gap 36 descent via a phase-dependent renewal kernel

2026-12-27. Improves [the signed any-cut gap43 theorem](https://github.com/eliottcassidy2000/math/commit/55fcc1517f6d05976e1905e0e543400b29446b76) and [the long-gap gap37 theorem](https://github.com/eliottcassidy2000/each-problem/commit/f283c89c1d1174d567bf5552ed1ae830492322a8) by exploiting the actual rotation phase of each successive repaired odd mark. **All legal arbitrary signed repairs separated by at least 36 odd indices around any one-cut baseline actually descend at their first coefficient crossing** (seed1,r1 excepted). The narrow entropy margin is closed by an exact integer operator bound and two exact CF ladders. This is not unrestricted Collatz.

## 1. Same physical identities and prefix replay
beta=log_2 3, delta=beta-1, r>=1, k=ceil(beta*r), b_j=max(j,floor(beta*j-a)), a in [0,1]. Move any subset by +/-1, with chosen indices at distance >=36; require strictly increasing i_j and j<=i_j<=floor(beta*j). The [gap100 proof](https://github.com/eliottcassidy2000/math/commit/28d8adc9e89b0ba0f600ab6def8fa5e7133375f2) derives pre-crossing x<=T^t(x)<16(x+t) and terminal carry C<=r 3^(r-1). Failure implies x<=Theta<=r/[3(exp(k ln2-r ln3)-1)]. [Rhin, as stated by Rozier--Terracol Prop.6.3](https://arxiv.org/html/2502.00948v5#S6), gives Theta<2^14 r^14.3; a positive cycle of period p>=2 has minimum <=p^14.3/3. Period-one has no positive cycle.

Use the exact signed DFS replay from gap100 with separation 36. Full r<=36: 15,311 checks and sole failure seed1,r1. Truncate the two high bits of the m-mark prefix (L0=floor(beta*(m-1))-1), so later marks cannot enter:
- m=37,L0=56, 1,326 checks: min positive residue 129660617387943 (47 bits).
- m=108,L0=168, 1,120,918 checks: min positive residue 975229896985871267844779290341945103466770479 (150 bits).
Floors and cuts certified with 512-bit atanh intervals. At most three repairs in the m108 bank. Using q=306,p=485 and T=128, failure threshold <2Tq=78336, closes r37..107. For r108..10^20 use q=205632218873398596256,p=325919355854421968365, failure threshold <2*10^20*q, below 150-bit prefix. At any remaining failure r>10^20 and x>10^44.

## 2. Phase weight rather than two free directions at every odd mark
In the pure mechanical interior, the long gap (two physical units) immediately before a mark occurs if its phase u={beta*j-a} is <delta. The long gap immediately after occurs if u>=1-delta. Backward repair requires the former, forward repair requires the latter; the actual cut upper bound may prohibit forward repair too. Thus the number of legal directions is bounded by
 c(u)=1+1_{[1-delta,delta]}(u).
The closed endpoints give a safe overcount; no simultaneous signs at one index. The formula concerns all interior original marks. We only count windows beginning at t>=6 and ending before physical time r, hence they avoid both early clamping and the last original mark once r>10^20. The phase advance along odd indices is delta mod1.

Define rho=107983/100000, t=1/rho, the positive renewal operator
 (Kf)(u)=sum_{d>=36} t^d c(u+d delta) f(u+d delta).
We will certify ||K^100 1||_infty <.99 and every ||K^j1||<1.08 for j<=100. Since K is positive, U=sum_{j=0}^{99}K^j1 is a supersolution KU=U-1+K^1001<=U. Uniformly U<108 and U>6: the latter follows from c>=1, t^36/(1-t)>.85, and the sum of the first twenty powers of .85 exceeds6.

## 3. Integer certificate of the phase kernel
Use p/q=9126/15601 approximating delta. A 256-bit atanh interval certifies |delta-p/q|<1683/10^12, delta<584962501/10^9, and ln(rho)/ln3 <6991/100000. For the last use ln(rho)=2 atanh(7983/207983). Take maximum jump H=512 and M=100 iterates. Every path of at most M jumps all <=H stays within phase error
 1/q+MH|delta-p/q| <.000151
of the rational rotation started at the lower adjacent grid point. With rank i representing phase (ip mod q)/q, define c'_i=2 on the interval [1-delta_upper-.000151,delta_upper+.000151], otherwise1. This gives exactly 2656 doubled ranks (integer comparison). For each iteration, the relevant initial tolerances are 1/q+(M-j)H|delta-p/q| at depth j; jumps <=H keep the next input inside its corresponding tolerance. For jumps >H use the true operator tail bound tau=2 t^(H+1)/(1-t), times the global sup previous iteration, which is valid for any phase because the grid covers the circle. Thus replacing a finite sum by an infinite periodic sum of c' times the previous bound and adding the actual tail is rigorous, and does not assume the irrational rotation is globally periodic.

All quantities rounded upward on scale S=2^50. Let A=107983,B=100000, so t=B/A. With f_i initially S, repeat 100 times:
```
ceildiv(a,b)=(a+b-1)//b
tq=ceildiv(S*B^36,A^36)       # 70909721788942
tau=ceildiv(S*2*B^(H+1),A^H*(A-B))  # 1
maxf=max_i f_i
maxw=max_i c'_i*f_i
z=ceildiv(maxw*A,A-B)
for i=2*q-1 downto 0:
    j=i mod q
    z=ceildiv(B*z,A)+c'_j*f_j
    if i<q: W[j]=z
# W is an upper envelope of the periodic sum sum_{d>=0}t^d c'_{j+d} f_{j+d}.
f_new[i]=ceildiv(tq*W[(i+36) mod q],S)+ceildiv(tau*maxf,S)
f=f_new
```
The sweep is an upper bound because initialization z is a geometric-series bound and the reverse update is positive and stable. The values below are literal maximum integer entries at selected steps, divided by scale only for interpretation:
| step | max integer |
|---:|---:|
|10|1192067374065792|
|20|1194660742541168|
|30|1196311151412122|
|40|1182980042438787|
|50|1181752208793088|
|60|1184013776357157|
|70|1166172573364832|
|80|1148446139984296|
|90|1131021017500034|
|100|1113825373136034|
Maximum across all steps: 1206826292062737 <1.08 S. Final: 1113825373136034 <.99 S (compare by 100*value<99*S), giving .989275659733865. No floating-point bounds enter the certificate.

## 4. From positive supersolution to factor counts without a large boundary penalty
Let G_n(u) count all weighted selectable sequences of further marks in next n odd ranks after an initial selected mark at u. Then
 G_n(u)=1+sum_{36<=d<=n} c(u+d delta)G_{n-d}(u+d delta).
Writing Umin=inf U>6, inductively G_n(u)<=rho^n U(u)/Umin. For n<36 this is immediate. For n>=36 use KU<=U; omitted terms d>n are >=Umin*t^(n+1)/(1-t), so their contribution after multiplying rho^n/Umin is >=t/(1-t)>1 and absorbs the constant1. Hence G_n<18 rho^n. Count all sets in n consecutive odd marks by choosing the first one or not:
 F_n<=1+sum_{j=1}^n 2*18 rho^(n-j)<512 rho^n.
A physical length-L window enlarged by two sites has at most L+3 mechanical patterns and at most ceil((L+2)/beta)+1 odd ranks. Since rho^4<2 and ln(rho)/ln3 < .06991, we have
 P(L)<1024(L+3)2^(.06991 L).
Set Q(L)=1024(L+3)*2^ceil(6991 L/100000)+1. Crucially 14.3*.06991=.999713<1. This proof keeps the rotation phase; no long-gap scalar overcount or numerical eigenvalue assumption is needed.

## 5. Two exact continued-fraction ladders
As in gap43, if p/q is a convergent with q>2T, |k-r beta|>1/(2q) for 1<=r<=T. The two uses below separate required window length from actual seed height.

r band [10^D,10^E], E=min(2D,50000), R=10^E; first q>2R. Failure x<2Rq, Lmax=bitlength(2Rq+1)+7. Check Q(Lmax)+Lmax+12<10^D.
|D|E|Lmax|q decimal digits|bit margin|
|--:|--:|--:|--:|--:|
|20|40|276|41|28|
|40|80|543|81|75|
|80|160|1074|161|169|
|160|320|2136|321|360|
|320|640|4262|641|743|
|640|1280|8515|1281|1507|
|1280|2560|17019|2561|3038|
|2560|5120|34029|5122|6100|
|5120|10240|68043|10241|12225|
|10240|20480|136076|20481|24475|
|20480|40960|272143|40961|48979|
|40960|50000|332204|50001|112813|

x band [10^D,10^E], E=min(2D,600000); Lmax=bitlength(10^E+1)+7, W=Q(Lmax), first q>2W. A physical cycle with period p<=W and minimum v satisfies v<2Wq by the convergent separation applied to its number of odd steps. Check 2Wq<10^D, ruling out any such cycle above x and ensuring P(L)+6<x.
|D|E|Lmax|q decimal digits|bit margin|
|--:|--:|--:|--:|--:|
|40|80|273|12|54|
|80|160|539|18|149|
|160|320|1071|29|339|
|320|640|2134|53|718|
|640|1280|4260|98|1480|
|1280|2560|8512|188|3010|
|2560|5120|17016|367|6072|
|5120|10240|34024|725|12197|
|10240|20480|68041|1441|24447|
|20480|40960|136074|2873|48951|
|40960|81920|272140|5737|97956|
|81920|163840|544272|11465|195968|
|163840|327680|1088537|22918|392002|
|327680|600000|1993164|41957|809777|
All 26 comparisons exact. Use the common CF replay in gap43 but scale 2^370000. Simultaneous Euclidean algorithm from two outward log ratio endpoints certifies the first 97,098 convergents through the largest required q (166,100 bits); no need to compute beyond that. The bit margins are bitlength(right)-bitlength(left), not floating logarithms.

## 6. Direct tails and literal collision
For r>=10^50000, s=log2 r>166000; from Rhin L=ceil(log2(64(x+1)))<=22+14.3s. Factor bound gives
 log2 P <10+log2(25+14.3s)+.06991(22+14.3s)<s-10.
Check at 166000 and then differentiate. Thus P+L+12<r. For x>=10^600000, y=log2 x>1993000, L<=y+8, and
 14.3 log2 P-log2 3 <14.3[10+log2(y+11)+.06991(y+8)]-log2 3 < y
by evaluation and derivative. Hence P^14.3/3<x and P+6<x. The independent ladders and tails now ensure both requirements regardless of actual r and x bands.

Take P(L)+1 length-L parity windows at times 6 through P(L)+6. They end before physical time r, well inside the pure mechanical interior. Each starting state is <16(x+P+6)<32x<2^L. Two windows equal by pigeonhole, so their actual starting states coincide modulo2^L and therefore as integers. The resulting cycle has period <=P(L) and minimum >=x, impossible by the x ladder or Rhin tail. This contradicts failure, proving all-order actual descent in the signed gap36 language.

## 7. Archive crosswalk and limitations
[Gap43 unweighted threshold](https://github.com/eliottcassidy2000/math/commit/55fcc1517f6d05976e1905e0e543400b29446b76), [gap37 marked long-gap rank](https://github.com/eliottcassidy2000/each-problem/commit/f283c89c1d1174d567bf5552ed1ae830492322a8), [Jacobsthal path recurrence](https://github.com/eliottcassidy2000/math/commit/b84afeba39c2e1176522ec348463ce1393e2ee13), [Toda two-state transfer](https://github.com/eliottcassidy2000/math/commit/b828c0dfed84ee0c215daf221ffff75d62a9f52a), [actual joins versus exact repairs](https://github.com/eliottcassidy2000/abstract-structures/commit/d585d14fb32b8ce32dc3e4acf5ff2c507f259ee9); the new ingredient is the phase-dependent positive renewal supersolution. A numerical 100,000-mark DP suggests gap35 entropy is greater than the current Rhin threshold even for this overcount, not a proved lower bound. Unrestricted Collatz and Gilbreath are open.
