# All-order signed gap 9 first descent with a short prefix and effective Padé bound

2026-12-27. The [positive-coefficient effective log bound](https://github.com/eliottcassidy2000/math/commit/d020f4eb39009ba606adbc266712f9d7d6e52c28) replaces the old Rhin entropy ceiling and turns the [gap36 phase-renewal proof](https://github.com/eliottcassidy2000/math/commit/f2ee164316145f11939e5539c861e9bf6e750278) into an all-order gap9 theorem. **Every legal arbitrary signed ±1 repair selection with odd-index separation at least nine around ANY one-cut baseline actually first descends at its coefficient crossing (seed1,r1 excepted).** Independent exact short prefix certificate and phase-kernel entropy proof; complementary to the longer spacing-tag MITM/rotation DP route. No unrestricted Collatz claim.

## 1. Inherited algebra and new effective exponent
beta=log_2 3, delta=beta-1, k=ceil(beta*r), b_j=max(j,floor(beta*j-a)), a in [0,1], 0<=j<r. Shift selected marks by one in either direction while preserving increasing positions and j<=i_j<=floor(beta*j); selected indices differ by >=9.
The [gap100 proof](https://github.com/eliottcassidy2000/math/commit/28d8adc9e89b0ba0f600ab6def8fa5e7133375f2) gives x<=T^t(x)<16(x+t) for t<k and failure implies x<=Theta<=r/[3(exp(k ln2-r ln3)-1)]. The explicit Padé proof gives |u0+u1 ln2+u2 ln3|>exp(-45)H^(-4.27) for H=max(|u1|,|u2|)>=2. Thus Theta<2^70 r^5.27. Any actual positive cycle of period q>=2 has minimum <2^65 q^5.27 by its exact product identity over odd states. Period-one has no positive cycle.

## 2. Small finite bank, no large MITM
Use the exact one-cut cut/shift DFS replay in gap100, changing spacing to9. Positive residue is -C/3^m mod2^L0 with zero mapped to 2^L0.
- Every r<=30: 61,480 legal cut/repair configurations; only seed1,r1 fails.
- m=31 prefix L0=floor(beta*(m-1))-1=46: 15,875 configurations, minimum 3477008431 (32 bits).
- m=55 prefix L0=84: 3,381,184 configurations, minimum 229507187574501423 (58 bits).
The two-bit truncation guarantees no incoming mark (unrepaired or repaired) can affect these prefixes, as in gap100. All comparisons of floors and relative phase cuts certified by outward 512-bit log intervals.

If p/q is a beta convergent with q>2R then k-r beta>1/(2q) for r<=R and first crossing, hence failure x<2Rq. For r31..54 choose R=128,p/q=485/306, threshold 78336 <32-bit prefix. For r55..10^8 use R=10^8,p/q=357638239/225644606, threshold 45128921200000000 <58-bit prefix. All larger failed words must have r>10^8 and x>10^17.

## 3. Exact phase-kernel contraction with modest growth prefactor
In the pure mechanical interior, legal backward requires previous gap2, forward requires next gap2. Thus number of possible signed moves is bounded by c(u)=1+1_[1-delta,delta](u). This ignores the additional cut restriction on forward choices, safely. Set rho=1.228=1228/1000, t=1/rho,
 K f(u)=sum_{d>=9}t^d c(u+d delta)f(u+d delta).
We certify max K^20 1<.96 and max over preceding iterates <1.17.

Use exactly the phase-grid upper-sweep proof of gap36: rational delta approximation p/q=9126/15601, |error|<1683/10^12. H=128 truncation and M=20 iterates; 1/q+MH|error|<.00008. Enlarge the doubled phase interval to [1-delta_upper-.00008,delta_upper+.00008], delta_upper=.584962501, yielding precisely 2654 doubled ranks. All input shifts <=H accrue at most the allowed phase error; all larger shifts are charged by the true tail times global sup. Use S=2^50 and upward integer arithmetic:
```
A=1228; B=1000; dmin=9; H=128; M=20; S=2^50
tq=ceildiv(S*B^9,A^9) # 177302345954088
tau=ceildiv(S*2*B^(H+1),A^H*(A-B)) # 37775
f[i]=S for all i
repeat M:
  maxf=max(f); maxw=max(cprime[i]*f[i])
  z=ceildiv(A*maxw,A-B)
  for i from 2q-1 down to 0:
    j=i mod q
    z=ceildiv(B*z,A)+cprime[j]*f[j]
    if i<q: W[j]=z
  f_new[i]=ceildiv(tq*W[(i+9) mod q],S)+ceildiv(tau*maxf,S)
  f=f_new
```
Selected maxima:
- m=5: 1264994593710815
- m=10: 1199005341575183
- m=15: 1134093427435398
- m=20: 1073648313192572
Max over all steps 1312320106934723, exactly <1.17 S. Final 1073648313192572 <.96 S. The finite sum of true operator powers U=sum_{i=0}^{19}K^i1 is thus a positive supersolution KU<=U; uniform 6<U<24 since t^9/(1-t)>.84, sum of first twenty powers of .84>6, and 20*1.17<24.

Exactly as gap36, the omitted terminal tail of KU absorbs the empty continuation, giving G_n(u)<=rho^n U(u)/Umin<4rho^n for the weighted choices after one marked repair. Choosing the first marked repair gives
 F_n<=1+sum_{j=1}^n 2*4 rho^(n-j)<40rho^n.
With at most L+3 extended mechanical factors and ceil((L+2)/beta)+1 odd marks in each, P(L)<128(L+3)2^(.187 L). Exact rational checks: 40*rho^4<128; ln(rho)/ln3<.187 by outward 256-bit log intervals (atanh ratio 57/557 for ln rho). Crucial product 5.27*.187=.98549<1. The entropy upper bound is uniform over all cuts and signs; the proof does not count every direction as always legal.

## 4. Exact CF ladders with short initial bands
Let L=ceil(log2(64(x+1))), Q(L)=128(L+3)*2^ceil(187 L/1000)+1. As before, the r band must assure Q+L+12<r; x band must assure no cycle of period <=Q above x.

First r bands use R=2*10^8,4*10^8,10^9, respective lower endpoints:
|lower r|upper R|q>2R|Lmax|Q+Lmax+12|
|--:|--:|--:|--:|--:|
|100000000|200000000|6189245291|69|75497554|
|200000000|400000000|6189245291|70|153092179|
|400000000|1000000000|6189245291|71|155189332|
All left sides below their lower r endpoint. Then r bands [10^D,10^E] use E=D+1 for D<20, else min(floor(1.5D),1000). At R=10^E choose first CF q>2R and Lmax=bitlength(2Rq+1)+7. Exact checks:
|D|E|Lmax|bit margin|
|--:|--:|--:|--:|
|9|10|78|1|
|10|11|84|4|
|11|12|91|5|
|12|13|97|7|
|13|14|104|10|
|14|15|111|12|
|15|16|119|13|
|16|17|123|16|
|17|18|130|17|
|18|19|136|19|
|19|20|142|22|
|20|30|209|12|
|30|45|309|26|
|45|67|456|48|
|67|100|676|79|
|100|150|1006|127|
|150|225|1507|199|
|225|337|2250|308|
|337|505|3365|471|
|505|757|5041|715|
|757|1000|6655|1250|
For x bands [10^D,10^E], D starting17, E=D+1 for D<25, then min(floor(1.5D),6000). Let Lmax=bitlength(10^E+1)+7 and W=Q(Lmax), choose first CF q>2W. The positive cycle minimum bound from convergent separation is v<2Wq; the exact comparison 2Wq<10^D also ensures W+6<x.
|D|E|Lmax|bit margin|
|--:|--:|--:|--:|
|17|18|67|2|
|18|19|71|3|
|19|20|74|7|
|20|21|77|5|
|21|22|81|7|
|22|23|84|11|
|23|24|87|12|
|24|25|91|14|
|25|37|130|1|
|37|55|190|19|
|55|82|280|41|
|82|123|416|82|
|123|184|619|141|
|184|276|924|227|
|276|414|1383|361|
|414|621|2070|556|
|621|931|3100|863|
|931|1396|4645|1313|
|1396|2094|6964|1987|
|2094|3141|10442|3003|
|3141|4711|15657|4532|
|4711|6000|19939|8145|
All 46 comparisons (24 r,22 x) pass using simultaneous outward CF replay in gap43, scale 2^55000; the first three r bands also checked at scale2^512. Bit margin is right bitlength minus left bitlength (not a floating logarithm). All comparison bounds are exact integers.

## 5. Direct tails, physical repeat, conclusion
For r>=10^1000, write s=log2 r>3300. New arithmetic failure bound gives L<=78+5.27s. Thus
 log2 P <7+log2(81+5.27s)+.187(78+5.27s)<s-10
at 3300 and thereafter by differentiation. So P+L+12<r. For x>=10^6000, y=log2 x>19900, L<=y+8:
 65+5.27 log2 P <65+5.27[7+log2(y+11)+.187(y+8)]<y
at 19900 and thereafter by differentiation. Thus 2^65 P^5.27<x and P+6<x. Intermediate bands handled independently by the two ladders.

Take P(L)+1 length L windows starting at 6 through P(L)+6. The windows end before physical time r, hence are far from the terminal crossing and initial clamping. Their starting states <16(x+P+6)<32x<2^L. Two equal parity windows imply equal states modulo2^L, hence equal actual states. A positive cycle of period <=P(L) lies entirely before crossing and has minimum >=x; impossible by x ladder or effective Padé tail. Thus every admissible signed gap9 word really descends.

Archive: [gap36 phase supersolution](https://github.com/eliottcassidy2000/math/commit/f2ee164316145f11939e5539c861e9bf6e750278), [positive-coefficient Padé arithmetic](https://github.com/eliottcassidy2000/math/commit/d020f4eb39009ba606adbc266712f9d7d6e52c28), [gap43 independent ladders](https://github.com/eliottcassidy2000/math/commit/55fcc1517f6d05976e1905e0e543400b29446b76), [signed gap37 long-gap rank](https://github.com/eliottcassidy2000/each-problem/commit/f283c89c1d1174d567bf5552ed1ae830492322a8), [exact repairs versus physical joins](https://github.com/eliottcassidy2000/abstract-structures/commit/d585d14fb32b8ce32dc3e4acf5ff2c507f259ee9). For gap8, the actual cut restriction matters: at small a, forward repair is allowed only for u>=max(1-a,1-delta). Worst cut a=1 does not reduce the overcount. Numerical pressure at gap8 worst cut exceeds 1/5.27; sharper arguments are needed. No unrestricted Collatz or Gilbreath claim.
