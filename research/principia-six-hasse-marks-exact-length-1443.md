# Six Hasse marks: exact shortest length 1443

[Euler's fifth-degree certificate](https://github.com/eliottcassidy2000/math/blob/6f913905e3532222cc830d661e93ef50f551c790/research/principia-six-hasse-marks-integral-length-lower-1443.md) excludes 1442 digits at the first possible moment q=205,169,369. The integer path below attains 1443 at that moment. Its boundary is 17^6=24,137,569 and its maximum digit magnitude is 410,338,738. This is an unrestricted signed-word witness, not a pinned Collatz phase.

As in the [five-mark construction](https://github.com/eliottcassidy2000/math/blob/4aaeeec80fd22346a2a05bb82b9b121328d0b151/research/principia-five-hasse-marks-exact-length-887.md), reverse the carry order and use zE(z)=(81z−64)Y(z)+64b, with E the digit-difference polynomial, Y the carry polynomial and b the nonzero endpoint. Freeze the first 71 carries to the lower envelope, find a real feasible path at the six exact Hasse targets with digit margin 3000 on edges j≥72, and round. A greedy descending-spacing pass uses 91 disjoint packets, respecting lower-index marks at each stage. For the fifth carry Hasse mark, the coefficients (−1,5,−10,10,−5,1) change that mark by s^5 at spacing s and leave orders 0 through 4 unchanged. The margin is greater than 145⋅(10+1/2), the uniform cost of rounding and all disjoint edits on any one edge. No optimizer is required for the exact replay. The payload is merely a packed list of signed little-endian integers:

```python
import base64, struct, zlib
from math import comb
L,b,q=1443,17**6,205169369
encoded = (
    "c-rmQ3s4mI9S89JrN&24(Z)xO4-z3diq9}u6U6`;MCAY_f(i->C?edhh;fWfuu@S`yL%u(L_kp#setEs2nMle)f&;X"
    "jT&EQ)QnLRA1KjS%y0W8vt)LzKy}Qt(>Bh0X7~Q@{qOnz{f?P_5`{r1%z)_-3{xQx0>BT(!)O=*L!dWwggRe|E<-se"
    "Fa<ioUV}vMfYnDLb%I2{g4%HsC3;J=%L{Xkk!XR3L<ig?vVT*e*IXpZahAxTw?y5#NOYy8MA;8S8g)UWh;ospq=|Gp"
    "T%=jAi}cnRBiY3n$^Ahr9i0?QMJr+`H)$UEc|=o6UKG8zaW>s;9YMp7gwe6Q5Gs!eqLqK~r!#Th<Z;oBb}k%3pC>p_"
    "N$Z#BUiBT}#F8o@<IyHz?3Z(eQ-hs^xJSp;F8(2^m+&e3nB^ZBV8Tz#pz+lhbmjVXzD<;m(_MWV8QV{*^V79$;MdHW"
    "^kX;H&QEJMPFMe|pC@ShI?iV9XC0$~zivz)?X$mj@6|+^ejN?vV_~AkTlaqI=X_TyH)!`E5DGK2s|br=86?9-FvC%}"
    "0}i_}2W*795NeV69^~wiIms&Xh7y_WOJzP?CUduPnZK`)Iqjg#!;i}R;t83<PszNmTIS!}lzHKIG6&iz?BS^JY7d3~"
    "I!EE4^$MF$D;(lz;=<)7Zu>$Cug*!~6SGsfMff@%m7B&c!_s+;YX;|+XL8})Y##k2m;3g}=j8Q8{NzLlZx~w1+k;N>"
    "xw=c7XIIPHE$!8@(h!v#gH_joCiT^n)9TsR1_+0WGlZ!@PP7OA*UK~out#^T(5_|LwOA`_sJDVe*QZ#!Z(z}lW3{QP"
    "SEThT(9LCOWSp`_`WEQ!t-7_@&R^Wfb6A@gqr#@V*k-JTHf1*JDAqlvMb}q9pMI_in?2Q!U)IPwu<F`bZJwp9iT!D)"
    "tM6B;jo;ALqK#jsd!NNNbCv4mde*-B{j})5TNPS;!?^Wxn6>L3-JGSmXK3ucw29{}ZKABHHT+cN`tOKEn{x;3*S_QR"
    "WxJpRwrTbGuv5F{!DiS9AHnY-5#EE@-~+>;GkjeilVLt|hhoI%*I^OjbLM!7euo(Ch!`D#7(Ey<Is!5JJYsYhVsr^&"
    "bn*bSbwu3nDp6b;iP}CA=}(tM@;NAykR?)8tVr$O5Gn4ukt&mnw6&d)LgHg7WOodmE}utTlA@{VNff<gH-|c;MNs9U"
    "nUtS2otCefLQZc^qUaIhX?!ntGEQ`%zP%jDGpjv06x0e)fBQ@b_b3p~=PeY}4lY7w)g`rEpLo^X`Sy=z{=eecOr7sj"
    "^fx@^JpU~`ZT7_TDce2oUjI9J{g1t~=AO^D8D6^fUN-&xY{t^J3H%T3p`nrd*iTcRt4)Fcm<&@OSj)j8VIIUo0<3{7"
    "u)s;Efu6{{CPOCFLL_pq2au0EYz^|TLgZoHk%!$v9_ETXtos3(k01|=MjkdEdDuSWVUCw%ZhH$k-D8<u+A2K7N#Prw"
    "3a8Cgc-01lKRB!K^*$zcN;dKSRw-=Rmcm!XR9<FW$A@>N@n-LIKIN0aPUkb3JLT|V=Pi6YD4&OXS;W?Xd%3cpl3UcA"
    "<eL4L*+Ad&+FSPOp~pkj7dlT@6SkzPr;E?3^Isk!Bo<~1%kuj-8qb<j(ah%xn_Quyi9XGZ_y4T;DRYaTJv~b^b<exE"
    "rA>U^t5c#e>)vsZmV*^&dD&Lj1REd~k|6=+LnwHIGqi$p$h~r4GJJ>pYZ-il9BeSSBM<9{JS=4_#(zg5uh9~@xl0r|"
    "Qlgc=mT2ZsiPHN?^sxilzKlHY7ZNSLE7HI-BK0c~Y3o{%LZ*qdu$xH!M~yT!)JTUf#FCq9EG?cDLwkbekweR9`g~dx"
    "br?09wwl5zW^fqw{3@8%EeWKg96$R0o)>kh9YHU&9Yho3deBklmbCQmH-+9lM+Bo|hEP)%D%9n575aB8S8Lw#R?TVF"
    "=RWU!e)dnX&+rVfF9M=r0eqnS4I&eY;S=}<I%|J}P~bWQAnsMeYQ(-M#J;77eOLF&oQv3Z?qiv^Rml7XV&ASKGS8@z"
    "S^iAs9T#ODbVKHY4`m+KMq%Yug?o)sI4NA=>J)|ld{W`8S4^D#zKQK?O?-T93WxZoa+cRR_WCf5%UY-N{krvhWI-ky"
    "Q?of?MJ`9K+|Dbj3)%aMm0Pv^Bd@wx#V_`#<{3L{*xq8NuGlg_y&Mpzw(q)HedyC)O~87mV!g3g?=h@55$iQ$z42J@"
    "gG%fN*8BLl%=TDsORP8SE1CCyi#=$i@SR=?w;QSO%`k;!S>cRN6rR}G#8(%XIOS^-w@Xan!=9-;*L5BLHY$ysZ-2zU"
    "Jhz^6$7ZrAIGd~7bNSYw?d%;>$PXr3d6WMEzW?wz$34ElStIXp_LVkjd|-byAUZ%@JZFVk?Q%?A{eBNY_+q&bHOB6T"
    "vuwA<to^prpC>!C^JEKT!+J2m3RnU$FcmzYH`L(_IR<OM4bI^#35If<B{eup?&B;e!f(1xI8W?xo_y#j(c5oJ<TL{H"
    "t`f}{ERkJboIyP#8eos#i!4&j4Uul15Xt-pk!CLyDPx>SBU^|Rztc#;Zbmw=E0(G_hD<$UC{dV42h!(KpHJt|n6;5~"
    "%{+@nbP6TQ(rHv@eV3wV8YuFWF_aK8ocb;8M-$9lXvsAeghO8l*Ea7Ho`fa~CLe=P|L-4{<umy"
)
y=struct.unpack("<"+"i"*(L+1),zlib.decompress(base64.b85decode(encoded)))
assert y[0]==b and y[-1]==0
e=[81*v-64*w for v,w in zip(y,y[1:])]
assert max(map(abs,e))==2*q
assert [sum(comb(j,k)*v for j,v in enumerate(e)) for k in range(6)]==[0]*6
assert sum(v*81**(L-1-j)*64**j for j,v in enumerate(e))==b*81**L
```
The modular difference is zero while the integer difference is not. The digit cap makes the difference at each column a difference of two sums of q signed digits, independently across all columns. Combining this witness with the 1442-digit exclusion proves the minimum.
