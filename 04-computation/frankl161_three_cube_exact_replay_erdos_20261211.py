#!/usr/bin/env python3
"""Sixteen exact Frankl-161 certificates; no numerical optimizer required.

Pinned input: long-mathematics/frankl-union-closed-sets at
244d20f886663d1b97aa9b6efa704b4b1afaa2cd, research/finite159.
Usage: python frankl161_three_cube_exact_replay_erdos_20261211.py /path/to/upstream
Do not run Python with -O. Model generation and verification use stdlib.
Scope and mathematical reductions are documented in the companion note.
"""
import sys, json, gzip, base64
from pathlib import Path
from collections import Counter, defaultdict
if not __debug__: raise RuntimeError("Assertions required")
if len(sys.argv)!=2 and __name__=="__main__":
    raise SystemExit("pass the root of the pinned upstream repository")
upstream=Path(sys.argv[1] if len(sys.argv)==2 else "/tmp/frankl_capdata")
sys.path.insert(0,str(upstream/"research"/"finite159"))
from exact import F,k,LOG,logs,problem
def anchors(n,r):
    # r=13 or 14. The exterior top contains all n-3 surviving points.
    c=n-3
    for m in range(4,c-1):
        for l in range(1,(c-m)//2+1):
            for swap in ([0] if r==13 else [0,1]):
                M=(1<<m)-1; A=(1<<(m+l))-1; U=(1<<c)-1; C=M|(U^A)
                Fset={v|(t<<c) for v in [A,C,U] for t in range(8)}
                masks=[0,1]+([2<<swap,(2<<swap)|1] if r==14 else [])
                Fset|={M|(t<<c) for t in masks}
                assert all((v|w) in Fset for v in Fset for w in Fset)
                forced=sorted(v for v in Fset if v.bit_count()<n-1)
                counts=Counter(k(a.bit_count(),b.bit_count(),(a|b).bit_count())
                               for a in forced for b in forced if a.bit_count()<=b.bit_count())
                yield m,l,swap,counts
def build(n,r,mode=1):
    assert 15<=n<=22 and r in (13,14) and mode==1
    case=n,161,0,'anti',3,32,410
    rows,A,groups,lin,rhs=problem(*case)
    cs=list(anchors(n,r))
    rows.eq([(('cubeguard',i),1) for i in range(len(cs))],'cubeguard','choose',bb=1)
    by=defaultdict(list)
    for i,(*_,counts) in enumerate(cs):
        for key,val in counts.items():by[key].append((('cubeguard',i),val))
    for key,terms in sorted(by.items()):rows.add(terms+[(key,-1)],'cubeguard','pair',*key)
    # Ordinary antichain degree moments: three saturations, outsider cap k-delta.
    K=80-n; q=n-3; cap=K-(r-6); L=159-n
    inc=[(F(a),a) for a in A]
    Q=[(k(a,b,u),(a+b-u)*(1+(a<b))) for a in A for b in A if a<=b for u in range(b,min(n,a+b)+1)]
    rows.add(inc,'guard','icap',bb=3*K+q*cap)
    for z in range(cap):
        rows.add([(v,-w) for v,w in Q]+[(v,(2*z+1)*w) for v,w in inc],
                 'guard','gramlo',z,bb=q*z*(z+1)-3*K*K+3*K*(2*z+1))
    rows.add(Q+[(v,-cap*w) for v,w in inc],'guard','gramhi',bb=3*K*(K-cap))
    if tuple(A)!=tuple(range(3,n-1)):raise AssertionError(A)
    return case,(rows,A,groups,lin,rhs)
U=10**14
WT=10**12
DEN=100*U*LOG
def verify(n,r,mode,data,scale=U,omega=WT):
 U=scale; WT=omega; DEN=100*U*LOG
 assert U>0 and WT>0 and LOG%WT==0
 case,(lines,A,groups,lin,rhs)=build(n,r,mode)
 L=159-n
 rank,tangents=data
 assert len(tangents)==len(groups)
 assert all(0<=i<len(lines) and type(lam)==int and lam>0 for i,lam in rank)
 coeff=defaultdict(int); right=rhs*(DEN//100)
 def add(ts,a):
  for z,b in ts:coeff[z]+=a*b
 vals=list(lines.values())
 for i,lam in rank:
  ts,b=vals[i];add(ts,lam*(DEN//U));right+=b*lam*(DEN//U)
 add(lin,DEN//100)
 for (mass,pop),group in zip(groups,tangents):
  assert sum(t for w,t in group)==U and all(type(w)==type(t)==int and min(w,t)>0 for w,t in group)
  for w,t in group:
   add(mass,t*(DEN//(U*LOG))*(LOG+logs(w,WT)[0]))
   add(pop,-t*w*(DEN//(U*WT))*L)
 limits={'y':L*L,'F':L,'S':n+1,'w':(n+1)*L,'pairs':L,'cube':L,'o':L,'order':1,'occ':161,'fibre':805,'seven':L,'extra':L,'env':20*L,'tail':20*L*L,'cubeguard':1}
 lo={k:0 for k in limits}
 for z,b in coeff.items():
  if z==F(3):continue
  g=('F' if z[0]==z[1]==z[2] else 'y') if type(z[0])==int else z[0]
  lo[g]=min(lo[g],b)
 return sum(limits[g]*b for g,b in lo.items())-right
def verify_ray(n,r,data):
 _,(lines,A,groups,lin,rhs)=build(n,r,1)
 L=159-n;C=defaultdict(int);right=0;val=list(lines.values())
 for i,w in data:
  assert type(i)==type(w)==int and 0<=i<len(val) and w>0
  ts,b=val[i];right+=b*w
  for v,a in ts:C[v]+=a*w
 limits={'y':L*L,'F':L,'S':n+1,'w':(n+1)*L,'pairs':L,'cube':L,'o':L,'order':1,'occ':161,'fibre':805,'seven':L,'extra':L,'env':20*L,'tail':20*L*L,'cubeguard':1}
 low={k:0 for k in limits}
 for v,a in C.items():
  if v==(3,3,3):continue
  g=('F' if v[0]==v[1]==v[2] else 'y') if type(v[0])==int else v[0]
  low[g]=min(low[g],a)
 return sum(lims*low[g] for g,lims in limits.items())-right


def main():
    cases=json.loads(gzip.decompress(base64.b85decode("".join(PACKED.split()))))
    assert set(cases)=={f"{n}:{r}" for n in range(15,23) for r in (13,14)}
    for title in sorted(cases,key=lambda s:tuple(map(int,s.split(":")))):
        n,r=map(int,title.split(":")); scale,omega,data=cases[title]
        if n==15:
            m=verify_ray(n,r,data); den=scale
        else:
            m=verify(n,r,1,data,scale,omega); den=100*scale*LOG
        assert m>0, (title,m)
        print(f"{n} {r} PASS exact margin {m}/{den}")


PACKED = '''
ABzY8000000t1}AN!lYxjwE`QUUQ-I&{wH1Px3DRAOn<)OpmCl_KlnUByCiM0s?{H|NB36{@>dF&;R|eTKw<x-TJTps-ISCop=80
^Ix@o>gw3&-k9UF&M2|9+o!dIts4h8^YUx+)BEh3+w1-K<ko1PI%*r-?w?*8w)Xk7et5z=K5gI1&H1Tq;{>h5q3W!i+c+3EZd~^+
_-<?EGt1Rx`^<j1)j#J9ez&bpTb-M6S-o9t?#~?iU~`sFJNoOapH<G_=J<@;c-n;v8$9lspD}gbxbk{e<L3RWv2d_n%V)KAxtUL}
*Zo-+52l~EuEmYG6yD3IaUwo|5npQ^Hyx+=oV~f#K6~qLBkmao9=m@ojyq1AY-%gcHE=Dn%+H*YTkErMr8BOn;b61JE8xqW9S5tp
(K$Odaq)BI%UW&5Lz|nM`7T$Fmpv9P=EU!hHsU88$2oDOt>WN!l+WOq?}$(5;MV<Y+-@y#ALnuul!eiAxVg(`m%`0^J{&}~w9n{`
e~hDiw#HdJ^t`qhP4UKgA+dQddO7AAHoLa*4Ufbe$T6H&-btM?nB#V}`M$AY)DK-H9zfeooAHJkZ)3$x&U&>O5BlgND{d)HuWx@3
x8qiFp6v4T=lQvO&#@T;vilqHbbHtI7<dudocGg)z7S_Q+S)OCawf$eiyr4GF=Y9LgO@)zq+=V?hG#zUf@{@Z<EDH)r`@;N!x+rr
?T#tL&6x1rzq|FL8$CB3%izeZH}1o?aeoeh_g^&!Vg!~v%Z))ZN7+L=@s4}70f>vz>??S7oinw>T-WR@t-h^;nZ!5PO26^iv^jPj
Eo{jCjKMh&+d0S^2HiSm={qoLYu>A!IQ`WLVnBYTw(z9*{8}BjKG}pi*Y}q&XyfqZ#dbc<R!{wI;{DgKm)eWViQ&QR7}?vVs@{An
4JNS3ytFoBJj|=(w;AJn?X_j*@U&&08|;*SJ?hUU>=dVZe7k*OMwG&dg!vS<XY#NsE_=oe(y~=Nh%JMMVNf`W+ukvQj-EvvC9aPa
x)*$Bj4D%DVQ#jzxjNAFRa{&=R&8Ud4*fkIT`#m^9S><OE+#$h_p^PR9&?RPJq`wwSH|Q{JjGe`_b?xQazyn36UdR#W0HKXjy<qU
tinG}*splFS{3>XYtiQBgo~Z=Z264ycFxq;JbBOwn;g@f+c77%j<WEw<23wxtWuvoycr{z&$819?5XYeWvoX!<c`-E6M`R{FhVh-
bu|Yzs}EfRXY$*LxlrRqYOG}1?^w{h(=lOr4`;;pG?QXG?3>1NY;XKtU*{rRbozLb$9Hk#dgGBTZ6B<@T$TEbYg|*`!C0xC3vlej
ORGBQ#S*<a{bCzVM%UB74QBBi@4zJa$=)!!@w1`r4dc1>LFYu$UECOLy>(qxtmt?7P&5O3Ze2>4>a(=$-nj3%y1o_fH`XZ~X<(M@
>mOj=#`46SFi|nXi@p}qFPxa6TbWoz#`I2@n>b0+9WOlUadfyC?=gv+ZiWNiW9F`lbtvqmPQ?X7?pN%@tdHTo^^#+m_?$^gAKUkX
p~|5-3WjjZgn#|(UmyB+<DdMyUSb()_V0LF_;=jE!hHDn7ar?c_VhGu?zQ_tN3S$Hed`_N<Q5#g*2c1<SG8cm(VM%bqc?a^d3PEn
aO!TijSRzFi@m$B1J9@HoY-;nFkZ*roeVF0yP{<RzMY&a`gUWaZx>c=+M$b8d)T4tm);Z|y3Mr>4qYt9Gab5KXF7D(rYauLv_scd
u}9aqV!)%D99Hz`cuIJ5;kg{Ubc-WfE?s(ZU2b03j^?eVMSjGimx~;pXAGWgH%}W_viUCH(_KEaaKb+{8uabD{<iY{z_$z2(bKo%
AK}pPD0Jx7OoxsO{Drr8?8g<nTx`Yjl#2n6Zk6>sx<Rv6OI&~3Gd;PrxSV5FgbUrDQ>V2bOP?<)mVLP1HT}EV`Pk&u$!v#_3B&F`
pB%q*<zjT6=gaBO@a3k4BW}3&{(L!kR`BI^Z|Td$g8F>9Sjy}3<#ae$@mT-b^X2l-6CUG9XD)2hc+T9q>C9<d(wSRw#Wt41<Lz+g
CI<}Nxv;c5-MPv^L4R&&!pNVaT?@}`<@BUKcUSszy~x3YLl@7cr588XPT#GM`Sslt{M}{;pI%)44u&yIcYR)*PD3xQR7O+u;^NKf
#ltGjA2;qkH%|U7{Wv*1@Z;LOvp+v>JU?zZ`YMwvPr7vd?D||f1#pTZdK=HBvr8<OZjJsNIeAKQ<o5hJa(d7Wo{3#F_$9l{=hEp^
bm?*vhC7yz_FTGj_F`P0&Ba45oqurOVPFEof|Tdo^;u4OcQJZqdEOoVJ?~Dx9t{SL>#|(Bux*-Mbm`)v>T~IayjZw&+i@$rwW>RV
N4NM)=)}ci?&-w!w0{`ldzEzJ?r!PBg-y_(W1i@R)14c4jdbUBx^u7*Wq3P=*^o0pQ#^Qwa_+*1sp;I=T+_RY`#kC0dAi4TJWv`$
x_1%Tm*?Jvlc<<p?p@r)O!qF_&6Dok<V>e~mq(pgJ~Y+k>xFgJHWu;o_4SS%2l#qJ7pjP_JYVm~Kc=rY_o?aYg>U_Qy?bO0<?Dqh
YR}huJM{Gc!;JQPy{Y9Sc4A?5;M+0xTRSJ6z?jkU_BtR4gArl4r>^%9k~upa!g%=lDK5Clk%>qt7Ky79FZg}cSOy&Bt5pyaP+r)H
v9Puei5XIQ(RWVxGB+K|`2MtS6wfRc*{W@ryq!DogJTa4t8f{1MPtaHVrLK!EiB0R`l8FO6dqbE?KgeS@b-6lnei>VukpaPR_kye
;j!vvFpTZ8+p!bBE=OR_4NoXMAiaqTR|tMjI-{{^w+?>yZs}XbOt>1@a602v`%4?cPE!PSHUd5^w4IhVLIQb~v83;_?2X2AzxFt3
I*RXc!n|Bx^1`6E<3eAw3_sSj0NK#{i5<ktv0CWRyYgY$F9irus{PU!`+NBcU=Di^lcMWBi2jNqj|+z=7TfNZaA0T!2gD9snsJ6a
Sls&vTTTyl{UDU`Uc+<!FI>)uHH5ASR+4xkoJ9lf&p4dZF{9_wn8(bG;Fexchr_{GV8Ny0`wGWBUWz^H8s=ulEYfPy;njP2f}<$w
iUGCsMq=v6>lwDpc)42p!Xb|kq{#=3BNoN%9i#g2VjD+H;rwU_Il|B3cLqZICX^G=N7c%Y&^O{dxx$!<N0Dt?@H^zQG`J@HaPe>9
Kg2oo{S73Bx83mUN7Y(z;E2n4it!Q#NHzjq&Dlrh7js))Xotf$WYk7UIB#Hl3%<nXMl!>?j>gy@K5n%`8zX6S+9Uv%;iPZ@fm7Qw
is03T384=g3v;-SGacL8g<IB~vhZkQ1>?^q;t(AH!B-Rhi6MCCjm|SMiE-uyqj9*L!yD{cLDq)TIk*I@_}y6aEy6T?F30Jmm(67*
*1`ClV9OW^zN0WixP5_<g#g{*bc)*yx21Obx$#rXR(ZPc;hW)007^$LVTYM$iY>$E?dcUn3^f@f$>T&wQMEF{J~GVIc6@LXSj0(&
FqT+_;`fCUhc06TTI)HA9P<^Hy+;6~zc0iu%Rg8Ma;JY0@#<;z8v)P=w=2LP<rG#pXu4~-kgLnfyggBZir73n;r<}MA?NsVNb9eN
&*Xd}COdM7?-}n(8mvN?9XVVjrfgUM&ECR?C3msF1KIK@am?!M!3I<&^B%^$ei9};0HCx0g~h~FmD2~9!pE$@eZy851&k9%^e%J|
jze6meZ7vsDFYG1TaIt5jQ5xR&NW5|U$`mnIGDFH0v!DUfnh8QO+PsR?T#)mYysgGUSj<B(FBO;KR>%V-vRrzoD=C7?qz8^e*BI!
fIXkyv{QjCJLGME&EO5m)(xV8W6ESj92qg4Zf11&-C^JLD_l+Z!@Qn>6|dOy9>CG?_H;bV=G$}&$XCSs9an}A4qe|F##gLi-S27Q
;ohQmfY};PD|`o<^2YJibdU=)erc77#S9;Gd4dIRH|D{T=>x#j^+C9HyUEpvsTGexUI3i;Wq=JfU$H9O0vc=X48|M6yqJ-Rz{uz!
(`3cYBR;8eqhZ9tb><2g50k!~{7P6@I2H0B7gjk#hmDp>t~&h5eYC<NN{nY-<<B97RCM4I_Y@X?q_1}Nv=7H;?DZLmf{M^70jP?l
^<hr*6^(Tb_=E~A=-nWxMgt!~!)M2Y?%EmOu@id-$+@AAkTF<%n*$NX6$BjHv3?cVz%VHhiyw~N5dmd9a>X7o3Sk3lE84?6h&SV%
SoFgA_s;$O-bIvHwURZgIYkQ;R{R)*oZqn%KABdE*p7oO!8-%+RJ?et#W1aL(bY-11`KV+5YZtpCVuwfzGKBYrRkRqNKjlbv7pxZ
3iv*-b^_0@IyoHjh=X;4!8=~w3Fm41_izxJvTZ|4dlf7g69ewW((NK`Q?Br*m~jZq^k5r;(ydfb?1bOxi4-$B-tzVHk3b2*nHPV|
O(!Zwul;+{UJ2dM6c5aeW^g}t;xSB_j&QExH({Lg3381wc=a0qG+~0fc7R7LE;z9hA?%j78>=r;jQ8jO9gw-=`2j;1Mr7zb;gip`
hwcYy$t_Dfu-Jz6)647xg*A&}hfC7+CovlKkbBed62kTM0U{8cehWR`$cb=D4r!mvlP;YVYd<0e?O>%;rfk4Y<N4~?b4BE+BqCOV
ur*7bR9{T%`AQM_mnnBM_QF=}n>%nDt5SX8pGBw^gG7&R!|gpyXMz(ZS6aJ>8AtBK0(kq;xqvdS?Td|dXinh|qbr!Jelaos!WQ@r
5Ad_$ONZN8uGae4ix-F`kUN(d?yb{aAZj)TVIt!BZ;ks7Snw)AFcAAk#O9ZN8F_fv#Ont)L4$oD^oA$ZwHGfp{1Rb81E9eUyXYMZ
FyRkF5W<mLKd=lUD?Nq3$3EOPIjm!BtjfyL3^=&)xZ{ZbVxaPiyYo-=-}evE+qWMJIcD*{eczZ1AVB3c@R4@EU;X!epK1yT;fLXn
^q<e#`8jTwrTOPe<o-EhyzhoTwEp$47ov?ng=jG;W-%xi!zFw~Sy<o~u}(NdTYD2BifPiF`-LA6zC#f{P4u2lAyPv7@+u<8i1)}D
hS+U~tI#rb>sS=GgSYT^PI2(I!i023ZxJmC@`sNa?u8;Fcx2Z}(1tSz3T%8KO`#uBPUGwh=4uSVo6%e>3(gsYsfgL4FmC{jjoGpt
&&BF=?YbbyR-6YMEG)b{obZ0bR-0K8HxcJ64(P)D%(MhT=vbVpW4dq>M#gk;KKob~5Ycgd4)9&9eA^*j#fm;0<0167=Ym%uuZI)F
lcfOeZPfu^#1NX5@MgBm?Lau8)iS0*EdA4QURV$P5ZA0+36mTVnkoG2AIIdA%kRr-w9SW(NU$l-jqoolKZi_bShOAf)h@gk@n0;F
v@-|*!@=ne0D;9boDAzTIP4Y{@^JII<HDf}MKBlxkYO}@N=<d-K&t{$q&*ui{=(wvh2D7BLm~e~;(48(q2ShHSAm*_`*KBIff*^I
>ysEJdNm9Y<2r815D^i5%NQ{xt#FF)vzU72d<gp-3$IXmnc99<28^-R3g*}dQSJ*J<GHR39q({5VmGJLfQW?sE+d1;3Xn)&f^XoM
5Xt;&E(#;c(_ZSKdlPx=D}EFsN-P+TM;94c&SAipcSaI{WS7IiNU{kut;i+EOQ;!1PLUxLO2+Wh84*i{i`{1ij`=bWIOh2nI7Z}k
`!`q={*3@JCbKzbldf;ZheLiI1H@P&mN_5{3!N803hCIsAn6$^f^!YvC6&4}6r6I(84HGYH*Us);iJ_I2ERXNG#Cru&S>z?EwGEx
V2slHqCs5i&JeIGi^Ujl?Tl&>1I{MgNDH@rkEJj|k6khb4AXtg6+sZVVwBvTL14R6<QN2jF-z~vATXBOGW|1{#|VdB6v${||2Yhd
*h!`nVc?F-X*0vXFt)<383wK}R5IN$YGA_7{RV~GFAYHaymuGH-I&j?$7il~Uy#`4Pcur4Pp`stgo*1oJVTfmONhZTgi%w@ZH(mx
ki;yODjvvrkzz@%30L}<@k;?>$IHChMnq#0$|lDCV#NpooPZecX3bZaWCdo_81bsWx>(~raqW9#q!@vfuy{m@;A5;8Dk9x?GgfR!
fhZ?{G+h@9iHLugqm>cj``|M5*mjIYWA_#7aPLN@BSLH^U5|m0>ihr!a75lG5%AuPvkyE3<;oE|#>Dh$g5dFuIR=k$8U?+K9t~&>
um!u^f*7@M%apre#8~4&`lJ8%kTFKd$&k_MIEIW7KHicc<2xE-#ylEh#&<Ntj7Tp{rTh^zhGRPF&Y<yk?;yfPE=Si-9z?hxOFs=y
Wz{vsB7lE_jG_a|hMdlM0cE%t=7=Jqj3;&UJw!G~(}m&XY*o<$h!Sz(j#h!J4tZk(Nyr$ij)xZ>!Bx;iMn$ROb;jQMInfFq)NJ9{
LHf?|VFQ}@E+N*VrImfa0g8}T!9lE7zdML{rf(Ir+uQth4xRqt5E)ou_?hzT845R3%Oc3dtO&!mGydJ9J5~qvba#h{rF>5eKMIWG
tw;pS)O#J}#8irh?<kDc%V<a^uJ(R|pcxCb!ePXSFmu|gVEN9KVRJ3<rWJT$?E}?IF%-aqFtKv0J8};(3Y$LzUNeWIUAWF2QF?~e
VbWTDhJ<a*;*x<iOq7q(>6K<+3)eTIb=^*<Q=g$VW5Bsy)D0}s$Uz6*BnK&WE(k5M;0(eW0{fYPcU}EtNDYWKMt#fByTOeZ8E(f4
FB%r(?f6~I5F3Uq{Na%?c3g?lZ3?m@Hrw7K(3dwyHo+7c&Y&9<UGE{)c@k|{jUKhf#iGX&i=&Q-p+Ck@0*V28ycZ9EMe@2rE{5yp
T{H%Nc#e*{Ve^MPD#q?$a{7x1&=GPtt|wR`hiPCnNA|b87(J$uSw;xb+cQfYKF~0|iBWpQvc2^T(;HYjx)x9=kt^~`=iG_G=-`|#
VSW|MYWMOmkg|w%LzpVV_y%{(;XVN22#!Vu@>m)B$w)qKscwhlT>k3m8Q0_F4mOk@e!=_igTX=@&W0Q%M)@&R2|zQ-54X^P2Lt(d
Um6hu=+#-Cy<l#2yfuFlNx9<NgWJ<H4<CC6<2aUEjitf7{1(?_fPxTfuwj~kw0x|jxktuX><i@#Gx!}9<G_{-0}BH9*PMTcEJS4f
3milcg(>v6=s*lr_?F-OsagE?2Z%vG#|z{5m*Zin{s&;=FXt0du>U5R8;?Isw{p2*O|M9<e4$e%3P`6PKU_d#O|c^0<e1LtHbK=y
PdF$R{6m$P#OEhgTm~6P1H=S1i93QxMa}W#O@C<QOjSAKEOXHCZ@>(TQy0vL+qH$IlEp-!$XZTJ;Dv1wl)|{&<XRtkl-%S>q)-Hf
2MUSk$;+u~z}BipSqvJ0%tcNr?GZPHs?iO_8fA7dh>A``Alr#ZkJ|`q?9PEUxs?aN@(|&IsmoxfHDxERsaY^{M@fUx$-p;i=^%I@
UniWFbR^+_FnCKQ6b3+S<8iTs^FdF{jB=Ih9hjr6P{D$vv^|m|rHQ<Vu#NuK1k+Zpnj}q{gIHOSG~=%hL2O0$Fu7No2WTtv{#AZ7
xvlioIa*i`#L#XblXvNgtVK2(w@{ix-)A8;$mg;FOoY9_0l@8>VkyI`RlEsW@G=Dw%c9T&EHs$+VoAoqj)rMP+9d|gO>SfrqzSmq
1ftrQ6}g7QM$DKYpdf7jM{KbQ*CjkKWn{4cH&ZBKz{S9YxxUM=02o2S)xs9S%<<p@3qz~`s*Gtw!UeJ&WGyzAwTQVcM(!555;+G^
F%Os~MM+uainn8S2FkAF0Z(QqPe=}7uO=UYyea$w!TUTe`2xXh9mnDk(D=cTFZhk!!8%KppJ@~b&lTWRfLHs)=6QsQmGuf{ZwL^k
Q2+2c8ZZLUJDORzjLQuUg2#EyPln043Y$4eoqB{LsElzZdtu5d^iDj_-+^m%mD<GuEk+{YYgJzegzkbH2K=;s{mD4r<BY?ITz42l
<FlH{ljEY)A-Cr{+a%{yb_ynbid_JE3eveOQF!B@En3M!bmHU0G7jdYm@tbq1ywv@0FVIO#83f~cAJ?v0qls1L0%%*K>o=@glW1B
Cfq6h8bGP#8k_|#OBiWi%|TJzwm~gqF6fGH|A7@Yp&pswJ%wP)lp_?5X>Jnaf(vjIyF}nXxJ0StL0DC!^6<Gn=3Rm0IN-O+pXnGQ
aaNmH(1%PZYru}gnCY0HX0mr=pCSreVl)Dy7Y7RkI;|QXXduSz%q2HX?byb-_0w6Hq3zm6;w)*4s58;`C+1|@c|20lEyAS@XVeMh
$`y>8C?|8J;zU~3^%R9m&O-rqa=Pk#7j{W2cbP=IhjZoCgZDcX^b`~g$tNqYO2T8~Ny3Bf+Kvkd$Em*D=G@N9!nsBM<%mMY5HFTm
yTzm_94Cz`iw+dCa+%tSO9r5@>i89_)~LC?a@;DnQ<lQM!8DpiXY7z-r{I;#+p-ghLK*!4T&8`^?uTzV98i!xda6q~>C+b#JdTOb
H68Wv`#*qcyt9747nAc|#WfS=ehKs$3%EywHA_1HbM=fC28hA%ft4|4iWpO%I-zuC>TXuN)Y;{b4f5r`JHXHn%*56{mOsHa10;nm
=5K5xei}s=LCWLs6=6yg4UO1=Gd?sR7OFy>>RZfYHwBGgV`=dii<ql#4piE9b#g#m*TMD1pghfdGw|w`eCW-RM`sClW1*Ga&IV2R
eXz3LcB=$ZXJcYn;nWTvXb<^7SoTrM>>W^y#SV%cMC%U7;fyy=k3sJLw9mh>?zOHUZezB3X^kDk3Qm%4`jZZf!jz)?#oq!MQ6!&%
Qi5UJgN$NFOB-ZIEwlqR?p)<zH>O+nc-;#}nyxEe%y7t)+q)Bo)UjA*>e;f97<Q6i?8Csv&*CudQNXl;!DvMvn}C~Y_+kg6TKwPG
*(k2A8rEUQV>Ol2xEWo_`Hmex!~&bbgN2JM#=%C-q;v8SpyMj1cP^~jQsSxeiko&e@JGQbr;shAr^H&>swFaZ8tNXdwik0SLpxyR
D9QyLdp05MgY@fb0whu);FS1l$VOZZ^mvIMm=B#2nYV7t1_gTIwkMQ#2CLxp`mq*)4rQw40Yg}IdV|)vdgie>uieuBE@oVaF@It>
02?u8y2GG_Z1Yn1H&r>4#V|-1#T)!ae!@|}%i5rqHwU4;{~<-K5uy(d(7^9!Ntxqe!t4CwVPaUZ#O3YJHqKvS-=FWl*z=EB>bqCm
*%gl%2$5C_;Bj^xP+g?#B~!>^lY&s(RVWAhIO%c#8QQJ`N7<4+{2>O2<Iu4BTI>;s##B@e1WQ(|wIUby$M9~dx3|wprm6fCq==^S
fCx+DhL#C?Sor0+4h0I`acS5kc{M=6Jg-<ZT*g_BOzTk9DnipX`_9m`W<~QMm3I{fr|=Q4gH!z0DHQUHm&4Q6#MvauS!JgXl*Vj!
$q0$sN-H1?Y%eGU`)fHUjSJ9Wu!fIo@)453UJv2QYccy6q-Rj72@IzDCM$qzwaTOi6R1MEk$CPxDG`<$Kt$AYgr74ktx7P1Inj>8
(xJivgryQz*rab?2dJn~aDY0MR9}qX`1}>1(v%=TohqV15@!pbMu6JIZ9sr3l$P<SRxXsK#hByryqR!aT)G&HYW%UtU}Z2`r3}Fc
Q~_LxVLJr8R}y1IDNrza+Wi*lS(<|p=pOe)pfLh_hMiYM*o-f`sB;P=V+a|FIjLNrIP&)U;>GUbIFb>C+JYVVX)kiTLP;x&GJ3|4
bvPT1AaZD76?1sqmjaHrK3^2+Bs!zW>Z!~y^7>0Cc$_5z%H|v~0z(Bm1=NDB>a2pBwH68D!ubNt^K!s>4mh<vr!)i2v;4JKO7FJ)
1G%?Zvjj1gIlpiMX8XpPu6w<7S!K4nL{h{AMj??8iO@5ml-xnIU=;*}o?+2n=vhUd8LR?WFZMJJ%h<DdHYxVZ10nVVVmdSS3{P*!
)(<Y=7D+(#xm8%o=u_pzO`fp0myABcyHKpZ7;^|ITdaNekr02z3t8jEpMVe7i$BfHM*N9t$(sS_sxRb3`B9mo9n0^GQ0_&bs2f}v
g2px3RH6X8bfp~`g0@VtBL<yFO8iX>ip1p$LSu%?W-=ce228vnMxkMUHM$O6M{6x$=|?5_%Gk35+#kv|lO_tLyW&km5*jTGII9aw
8FAJsX$*#(F)4*0lBhhFYvK?v#3^oukwdWz!^m(ncZQKyJaWd4!&J3RJjEqpEZ{TGm<~!)-u!Y{t&Am65UT)|<^M(Vl>uZk1A`Id
5ZuDJF`|U#+%LeK{bI-}A`XMdIO=Vg+pOmsQO0XByB87VL@vXw6O)Fssc48fKGP>vincPp7qjzb&>8;yc|m6kV;u?0kgGQsbiNU)
NK+$}k><*5@L<7}hap4Fxx14B5WH~+JwPrH4$QDq7M9WF$UO7^dvpm_a?S8Eekgw%;bpwrJ~O<$v%c`M+hj4k!~j-^v{(VXg!D4J
goZ-h8DIYHQBn!Ds4D|Z=G?WOSKOl=VuYLFDzpqYJ3#IXH)H9jC&Nv=#F619*ta#q%~*i+tx3@gL)qYu-R4gy;o}d$V#=75zQuIN
y_nM({>8$;SIR1aaxgHO;qb$n6@P+D7R-<M6xfnRIJjqZx-e=1{Z#cWc(6Yo9NId?UF%RR%9nPjTcuNC>g3&%X0N(maGGOK&f?&i
v)++b;cU}DWUavvEp2R~1cL4vWPd+_o=Ovd!-#wLjH@xNv|<i2P-0>84&1w`iGVm8MXwI7fsGf(s-3AyN9Le&*WwTu0mAWV@cx%v
^9ZithReb*?A|I^k8Kpbi7ym8hx#=Rrz^)#e<AqDSQlR1bqN4XcJh=rGXu-#L;>t>el(~?4<p(#jGn`$U?a8L#jYD5-G#lEQwr8y
Ow0bF?YkY_Z&uLzZZ=G$@;U=GUe(D9Mc$@wDe_*+7Y#RkE6c<H8}-yJ<LihCd^><n=Q0YxdagcNM%bt{yctOEE|Dn!CP<|Xi&j9O
YdZP`_4Z7MwIp&j4V6=%*^{BPpu{fXY3yQ=YQ4W;e9FNYD2NU>s(FWxq*?0>kHj~D&>Xd24$TiqB>oxzTM@p(pGUn$>T1LQ8MY%w
A(jRe;`DWgo-bvMwyhM@6Jl{xq<F-g^>rejaiw`Npq}wggAsb0e}a00E_nzB_IpV-je$Mb1UtieoL`rQ(t$CI8j!3|j!XeKTEnG=
160cc60>$1gO092c7Ss3L>^enC)5{tEhH#=@$Ytd4(qto#&DkfLYU#e+5Sg<dn`&OonMIu@T0-H=5LffK{fl246?<Tga!ax{yFT^
90E8n#{Y%}Kl=B#ah&m&&*VnOxM<SV`Fk3?S*$uv7%amJ=kHS6sC*V75?=1KC=BX#uLc0%g<*IBq^jx6cDS~#R|W~e@WK?=75-QF
DH1863Ws==jRfXtHo9#X#Bh+tldDex(Xtng1-n@p2Z5OK*0j>s?ln%iEt7MM@c<?)&AF6~T+m9%959smC|RN{mlf-gS?)+WPSI!Y
{A4vaR0<WLGIlBQd&!YHe&wJVY>RqTQ0OJNL&1Y0WrfZ>hvX)}3)Y+_5Oj1^sM#4JuYf|dtrfu1mgP#h^+`Sr@m3cwA6JD!hQ}gI
1L&mYGicuefG2ArRh(P_%3YxdEBqhn@}Mw)FKdp?6__x=u!6*dftPWdn{_`#22gUK!eo%Gn??hHKEeSkj^^(dW4x}^HarKKeRwqf
Jz<in%r=V^c`b|NU;Y&lT;bxsVD}}kvQf1vwa(3a06yPT>l7k^<)^8V9q4Y8rbLYJm;5fNmWSeH41bZ{NvSm%{(f98T_KoNrc%~W
NAdA0!{04VMHO{Vib3Fjjcbun)-=_g`R=Z~a0Pv+cB@jsEfiIvS}s%7)t8D0TR_D|RhR^XkfCap3c7+L@T_Ag<nQ3kAUKqS4>L|r
w@29uXqM$8YIquOew4cgaaNS>LfJ}}C|7IDQQf9?RgaQ^9=EGmRuChr;Jj685}4IOtqmo<IU*8|0Bty-hM2m}jl=bKt{dp@%v85F
`m)|5D#PN5oSBeAX09vht+)kTx-2KLp`+mXpH9w(lIxwQ+bbw;_oN(QZ6<`rBQ}PB_0&=fs2Fkj6*xm48fYCn8o`<I9)^iF6Mp2-
(V6&^r31)Pk|SQL;RR4G4G2J1vRvzdop(66&!B*x7s(%u%C_m>bf=c5$p`S&l)Y_8ejo@DYFbDN)Wu7wX&6HV&LbQG>v3<E^*N{{
u72eQOmSa!7)NB3T>%7d?y9<@p^)NQ^7cZ9rYWV=SXHs>RZ-N1Gd2|kG-#<@)dMvYS#%e2Ad5j$twj>bD9hw1D4T#hD<%@M7Z2;e
Qa^=-_d=<N=6rC$aOtAsbqxMk3Irf_U}_`va*O4ALDoXGPBqNfrDZFMJ1T=JRB?n$Oqe`Vm$)=krME$L=ue_&3jXbzl%8(+9a<vk
@}P89;&X;5<ZI%}t=ypWb(M2jK-X}@2imzJ^@>tJW#7QVj@SR{a$UoSm2pm!DS<FJoy-cXq<b!*gOC;sKT){#fHIi9c&sQ`jg<)|
KBz&UBy4j!55a5Lh?u^QoP~;gNkjm`211j8A{g6>j99EAgqH3jz$H7K`whwgai3P~fRZ)fOE{Rb%Mkqm0m7qgVC=T$y5q|N1Y`0T
9x|T;T9FZjD6xg;aT~{B6%TmIRu2KHVKzP%oxW#&vcBI#u?^r|aR(_Mt+J|k1w@UncYufUO-u~W@ByZkNuU=uiv^WI0SzxuzhND>
uz}cVKsS{qimTp|{DRLy0fyt6H7E_h66<i}@JJAJ78VUF2|bBK14z}*AiY_?fmPkzWXMG!U8OCGh)DW<OscEu_DOhpNL>XZHC(}M
RcNTy=%z9Cx+=qBjNxhOpeVp}4jCohh;6iug-}`YS*Z>vY<N-zvdV9W9WZ;R4@+!TP{w3YRJGGI2>k2sB+2OkS3-y)5XTOwmDf9r
6ZH`4(mm-nM3%*TgoFtk8)a=cHO;q=9m)z0e}e2%ss02y8e4A?Q2kZ`G)k_KStz<OWHIDmPQdm@iaWDXMCSPKgIKK2aY*J<4I`G^
YVbYGC1tb4c$8|$@pX|U-M4oxr<jy+D7d1M@X6|vA_sO-D!7W<JW-0$TthdZo!&=viVJ@B5Cvd1f^$j4tR!4l@AO#wyT7%dRi*P2
qEkw6vYd9Pcz!l168e-#s#T#K6Y8Ddar=|Fn<KW}q}(HD&e|c0ICYuSz|cBBnG)$ccR*@9`aP1NGcSNCbb+mt1utDQPcX3fUrZgF
M>Hw7bj5$1h=jl!*C$jmbSWv-mzoCy)%YUDwx=J)qbxr%;DS|kypxJ{R*nZtAbdW*K;&9WJ{gk#J!Vk`gH*nE5cEl<9c3`F?D~{Q
GWO#;3-@MNYjy(E4lnxZDIueT5+3cutywN+GI<LOMLSSl6rW>afr>-B1{d_fI{i54d2Ww7T3Kio=}zIXS24aONXe+vlyno4tiU?9
KO1jKb^83u{Y=(afIRxoD1)LWau_bG|4+TVs{g~NEUMy*!w}OJqSw;fg}xdKBY&fP5kbs8z_RrZBnHt*Ok#kN%+F`XT0#7*uHSn7
c-7zE?OVs684ml-Up78;3)_D@01HI<SP+c(!V!ODI}jYxb${TNDRE3PT9~t96rxJDhA4!BD)Q@<Uu5p5S_~fnk_wRFuy&I|!Glr7
5@3i~opNLf&hY>fH{y8$hR^{CLv+<a5{8KFVi;m|>z>8Cp2MWj&&u>!Y??L-)12NoQ3!zyL?Ki-)mQ*}dp8U*lrjelVa!u7gz~0@
AyDgL=%H!FWbsusghK@rwGbc-aV%C1p{wQ!`;p?ie9<v`s}YHLrC~m}G*=@MBlU<5i7xVi=FHj#LJ}q_0g^BvyFTVCoup_Y@7i(^
-PBewI5C$^4ni|61;~=hkDa_Qts_9Ag=6d|)Ppce&?sUj1fq#fEE;m56A4bp-$lR-l9a)TA<D{{EIdBODVj(jOoFIFA9hQK1*-Pd
rvli-5bK!Ogj8yPO;n+`;{DNZ5vMrf+-%lwpJkk4NC4_`rIko6Li3@L_ku^Sg}p+TXjs4vv5_*KLMj}I3aJq4M5F={{z;^w%LgS=
ag+mMo&Fg$0f~OSO+Q)Z9k}PZ5|60gMip?MB^Q9_TAPIc78t9tsc>(t$_#vBx&9vb#FWg5C5A`h6Mi(tCsI%s!dG=Ze4@0(CoC;U
d}8$M%2FR2gZRW$0TnwZR3#3CRrH-$#lEISfE<4wd18qkOt1ptM?E2mDvfJm6mEXdsgIr@MXW6P0%^<Ig0KCE`TacPq8cO}tm&vT
p^H1r*q>CcTwmy7C3Io64nP+Xw%i0Prm@zsC~mhByy&^P-@yr9Y)8`sFH{gt@FLt*Z39UVX@Ho8ZDLW*@FZvfx~w_*H>;q9VEC9s
F!Ip=!RSlsd_*w1c$35}n(7mXTa05!q44jrx5O=`B>#k4=%R>Q>}sTgO*E>|fkPoX0Vc#PmLJDqiJ|q{fLp|`S9!q2HuHtLf^l9M
b^;g6s_ztmHBUjvMVHei<f1eKQq*+qx@I94QrG$ea?!Wf0TL*yXwpP3wpBrlTofzj7DSy^SR-B$i~bbzOL&D3NW8+bcEl@&)RrKs
jnzjwaI|hWp$mibgf3Q=_Ah{jBE%7{P|(mf3qH<QWmm~^T=_UgD>@W5TY?ytP{IuixyQsXoXAI{bhWqu#6X$*6Bl#B7c1*_0X~UH
Sux!biY8HFsA7tk#u?|8msV%m$3hh8B2D5O!UjmRmukPTjxJYQSjX*VqEkrns%V;62THcX$Da@DxH7fEI;{ObtRpNyoe6e$stfFx
P6ZsL@s&m<*kSRTL;GosG=Lqbx;PK)@CX&yQ4}r<?2xBKg08EkFR@TzJ;XYeK)N9T%w`ni{~h?aMjbGuhaGYN9}qh`34H8g86J%8
rYs(TkGNx{c?f)*xqM{SptrRX?D*NiJtOfW4-#lcw-Ux=y_QJdL_Vh6ApsvpC0PPKnoPBTkE=>10UuX{D*+$-7}kM%Dk1@B6ETX^
^$H3SE^3|_^+$=g*rq6h0-=IPeqA3)3z^S;C^@Mhu~6VWPk2DIlv7nGG1PtaaK@Se2Qrn)^0U3HhgjZWIovcnGq8H-D)0P$P?`U-
EUu(xT7oi*h0i<Dmm$|=l6E|egaEi#x&gg>(2n3F+On_vg7Il9dpKEd*b?ACjaK#WA>86Htx~&3@?GrRBToNBFtCd+iH@8qBqvq!
-HC-*2`UC33=(ei@D50QVhs}piLg~z0lS5?+@>B_`m-1j%}~v~xx&uIFv%%5<ac{Z+yryNutnjB=n0fmm-z|~*`iw!4yh&v5%xf}
eM{J5n3q9tV^oRi&qm$bYuKc*lZe5IUQ$<oQnX{qIf5V$tI+)|s$Z<0;79~r#h)O*aQaE4Bo<0%8&R8>ctE`QyA20WU|~6CN7eE$
?nL$JJI#KEjF*|n6Cv4fHf_S4vS!R|1m&e^JW+ZI;@nC+WV(aVMCb;_W_fssnLWfq&}ykC9`b#(sEBPg0sus=Na>UMXE|aT*M)om
n9_M=h*DyV7|w`QrKuEdiV>;QBT<iKJ!hdF>$)oWu%nKV8qzrpxFT}=zH|&s>opS(i95TAf5a~m@+j{EM3~*`jgxC)^?@l4VgVu0
K0nCK={MBb@n~YEE!-A;ts*NueE_z`ktjv%z&BN0`$TX$yD*Olem%-TjpI=XBxj9Us@O(RQ*)|@Zc<Y-ZuQBowKu)GM6ldZ5LOQ2
4gb?}6QMZHY=PK>m{w$wh&9mNOZmG>Lg56<;U54Qr_ltu03-N*hNu2MTi3u+*sgj0<2c<-Mf6>yr2lkI1k#jdSFRXt=gIGay1D+j
9OeEEUnHJ;l|^ktJFSfZym+{S)$_2xBNuSOo&bgeG2hGp0B5yY?G2)NR&rz7-nm#t8L48>9Tu_FNKF+RQHhx%25q>61Wa`WP5^;q
s)0}rWu>TE=uRhF<x;K^u{KIm*9W=ZB@<gxFzC(<hO@3R+Jd4GkvzaKc7K70@V6w&FcXFt^%%rMX=F&*#HF_cWx9wb=mA;X8f-uo
qO00=AuDHk^T*gOBx05jFetB9>!5ckej2JFprDi>78hl<A(pt0Nq;9>L4hRUWC&FmweAux@^bvK$AyN5!oVpOExV3dfBE9<-{f@w
fU$Kmk;s^`ZpadIgSk9yQO}(E28B8siP)slrkYuB6CCGy-4rU!Hh+bsNXeW<ilkT~sODC|Bi!z)01e1P?cPLwp3?*X&X)RFj19Lu
0+H0$wW+1gQNGzUmK%qu8f-$PN&_C`ON;8VwTU%;NxySbrI;@uUaHmwB5Z0t1#YIr7FMb_K&Aubsw!e(^{{%xR3eg!EJ26<EDJ2M
*^CT1$QU0N?NtcYcu+#NBm35Z`35~u7r?a4;8#$vn`>c^7It}Edwx|#0g$Ej@g&253dDhlS1brNI*Ji2=|4W^T~&5pX>P;>y~^g=
5_o!LSpj9<tWJZQ^wCU))0NdHSf`p5>)VqtL1o&JlhBZK=_ZqiN+u)*bruF?z`wA#3JI}72qapl-?3U`CqQE`f>Yl$Dk$Ko68nQ3
RIVD7%@k@AYp`h}h0X1R$W-E+`a3Sv?KWWJN@6f!x@2^L!PKmcllF^BQ^Iu3CoNcQxkzOfv8$nl*ieWki34q6PGn^Wn*^IDQrQwf
hujoY5ZPz5CE~O)LEKvcF>b+m>7@%_fq<mOgW7Hig>6R?hT1&u$ZY7<TzYxgRIi%sF{uZx+P&$n%G5O#z5*gx>rX1*It;x4bek!M
xbt|O%6ro?0~La<)5aSbEJ|B;=(+bTKnV8ZX`F)RfkTM}(q;4XbLML#Al(t(94R&R%5vE4Z;{JgRG!w^ZDVR(gR_LfaGifaOgcMK
A<=ekUceUQuJ5r(!aW%krDR<wf|2kgdbTA6GfiX?X93r1Wd+qpT@Z2t!+mv-<{HB}0hG>ZtwJcHdLA0TaBKH<b5Jl1y&j<?xmuo`
0{`v0*V6(eGy5ZzME}{~$6U#Q&>F&PDYdw^brz?EVBqsZ{aqzA)G!rqpK+d*!;qAoy(RF2_+Qm8le+IIomOv3i$N)6rF7V+*3v@G
+QluDo@@^Ts+NgHcdk}lUr{N3*k7&1w)_CpDOI^N7HfV43>_AGtz`C(>so@9(66}J#e5fZRGKY8n46ods1ZMf{g@RQ7wWnghQQ(_
a!YJO+|Be0@*cu#e<%T}H`g>uLTuMz6gfquIan0QH-o6-Fdd`mn>pS&w<bKU<3Cfx<vN<%>rJic^4*>(;G9hid76uV81m$tK`}0p
AaWrnrlI4)6LWL`-4A(Dv#aHUzI;gvlKSN&`_d^0(7j?(wftoMeh+L&_28WBFw(@En}ZU$;{O10Lvf%OwIl{9<2EU%Rt*zR$f;on
s-Y=cdI=nXh}CzS8iB*zASNLED};8kby2ad6mxDWj-7+OEuClQN<TdgRN|#7m&ppRE^ROf6{E^%I=_Y^J2#K9ZX#N2!xP=62txu&
Ew&-!2}-xlNYqI5x{2;dM?H(dCi__K0^!p4?@&7P6{6w!Q4{ltoZyv9HtBUrRCHn;+{b!bO&xIEa*66>`Tz@n!iUMSUb8?Z{A$rD
ClZO!iqHpi4$MK2FpYeYiR$U_Q@u?v;P@wyMN)*yuF8r)fa^hB;`jq#${G$6W^Ve=aC%&wy-DZxcUVbPe6@!n`2u_(7+%p}Q9HmJ
)U0blKfJkP@`O9k-DxAPkj}2?`V-BTx*-Di3Nx<}6RAjtYf@Ut%Am0WC~0~d@$}U*MXlY;O@!cjAFI%SbZrwQ)Vo=PcGdF*lAE6^
!J{cZMRm!OA}&`ANamuLh4H+_=7IvS=Yk_*WPC2>sT^i7JSa+XO?Hiq*{1_g4z1;HFx+)p$O4Z%OIJ09&I06XPan8bYD=4ty;m?q
k+v9fI#MUFt(ynyVf%7B+h6F+9cp7f0sI6(DJTq#z(_x3k=RsAI93Xu>w^LqJ8~(Za)rwixeMikN96xlXpkalej#u<#_-7jR8OfE
VLd`~DL-puSo`}8UyrsIs5zn-AgKmA8nZ%kEdg`76}T*Y`}bf!2<)FMEOh6>iFL3!KQUQYs66gO0rOSC+hhk@v?|gLwOOiv!QR)J
aFoIK^JT@e<}@5xRAc!&h`+Yahpb1DGR|b=C;gcT4IgmW^@u&M{0aK5ImBi8!IiH$QAv%q33_>$KHGL3DV#RUxm#=tvhz0xe8o##
ltmJTFqg^*G?&?i-5;<wr(2^=Qn|a_o2f=iS|m1QL(OYM@EYF|{}B9xnV=*KA*K5{$woLzz)h4!Bi7O>E88k-Izp5vY?N6Q4Kl;a
2P0)pZL%kdC%aiSu|usd0pzSb*p{BaY_!l~?BFuR3z#giy#9HI3uX8KbM6-FDY`^JSJ~O5$F~fr-mP*?C}zTs7p6~@(Q4u<w2V+d
t0zO>duo_$5?9Z*&D?Os#n_pf1UigQ-8Q{qt*ofw+ctqL;e#vrKLr=rkMf66<tRh)EUaY!m*s~v*2fP>2%hjy8Q32sYyJj^JYO90
9-rbr@WX#6eCae!Y3nrWFO_Ib)Vo+2E1ayh6KlNx$&Blo4&fA$j=t6p?)Yb7SS-;dzp(|GrM%gzrDU&`@Mw3!jcHZzibb|VpQ1z^
)jwi3mrYf|tiwp;ZsHdZiHzWK8Hof3&`9LiB3!U5=1JZJ<DFtCvNuQO?0F?AKO!#jA^=8CS0=zURy8cV;a+Egkzw0<cEog3UO2yJ
o<t+D*kx}_;Z1-fR&(4)U^3B2XIP0wDlY>xG912TH1bN6jA-N-E^eT()G-<f&4Ze7r1)`c2IX3|327x|_nGum#W&QWm#PbZOb+D-
fJ}Bbp#t8wT@MVmpgm;L)d%bd-4dCU=nmWLZD;goy@sJl=?k$pfvSN3O->DaLX%$HH`+wmdVP9*faLiCl4>#yKvJS*^evP+foI|8
NSC2J<WWV}SZIepDzIF{Ks$Ua)wtsje-OCilE5@fcfDqdl@!3;;_@4J6kZDRH`L$_z@uWLO<p~%AQ>1X0mv(Lc>s{Ea3BDwWv!xF
gv-D%DP+ZoMf#7MjQjEM$LXRt<tN1KV)jgK8v)4hye+lECS_9Bp^Ui>gsESR5?5$FH$~Q9XQ6jN;*!%BiT5d18+d?S3m0)o2p!x6
CcEAqfl2qlBr;j8?<!qAk=>|`xBPc8`YiTCZEg3TrvQCP#4_uS30aO~vrEWwy6YxfCzELJljZ?V>8u7HVO2REfy$djZM;R1kVxoO
kRf=oJa}?RA-U07>;x)naSP8|l2pc|v&y}MPhK}u0VpXbvg0Ky*8<;YCs1kH*<eeiwjNTcSr!HjWqyfNw)slk!eHu>5TUh|Tv@`@
7SVw~M`D)d+aeGd;$9H6oQi!3T7p1w61A-U`$9=yYOkJmBEpvLx<=S?OF~$%r5p#smh%zF+`0z9W%vLOxP&<T`68F|A(!II61mKS
6S)kp?j~|Mt-MX-atl`mUMYb=0+ul{RD#atp0k+Zi#)l&8$y;okRZ$362D{*<rLBe7r|g+rCM<+n6ZU}C|<xUx7tq;vqVRPnV2Qy
9v^0j8QC9bxw?gXCj92I{SjN><c}t>B<XRph{ZKq1T7(!xYq+MjY|u(JYH7*6SUkC#usRbG{#EMayn6J(6af)i9<sFySoMHWkZDh
a7dTj5Qps7+Zg#0=W##LW^JEBJ-NgrQ*j5}A7j-7BAdksfJ8P6Q&hH~5cdkGq}ovtl<W$v2WTN~orwAAAd;Y@`G*80TV1bHq6<lg
N_MI53W~JY3*g7<b{2~rad&y}V@kMy^P(7)@T0{&soCPrl7b@VNcj;r&!FB&aq|yC{>3_#AoGly5amcI3ycmm^&v(%O+O<@X<{83
W1VTfRv~1c7$xGwmLO%9oU}kn_+M=~p^S%X2CzWNKHQa!fTAREW?>=JI0;zB(Cmp=LXKo7WQmtwAJfB=i=btl{t1fUEj%yO(vyp*
WpmvbP|KVeLM@l0HJIh^CyW-8<xsm*QfMWJ>d%{$3227j<TNaadlAGOk~;VUh#B{x=lb7(m}eP-B-gpS<{!NK;dmY(=8{Pyh?&iH
31Y(H_VGZ>X4VLGznk)e6Y_`XVwH&Icbi<fh%n`70nuzjCC5TBUAsjT^T_WPih1qu5yh;{zo$;s@ck^-z8QMlEYwl$*r1=iY9g9T
k{bjr!*U5&L?4SKa`HsI!gNMlB@4@*<)QAbpED4(W^xgM&z1P_?QGYhZQQdf7zep?%U6G&9|__uREwIwMS#jp<5{QFtm;_kgLT8G
hz{<t^y5VjSYxW?=Y!70yBm1y$fMK*A<=usz#|+bGc{0Hfs$OIkXU8iAD58iP<9suXh_8h#AG#q8zO)<F?@2|Z;Zv7s3GvRlK3DD
sdwNtN|bG)+hM$49c-cIwVB`v(XCh=4JWbXkh^Rwnr;XF=uqtyT9Dwe1_r&v?E^zZ$KVJ+z%>%a<5FlajS@O@%>?qmc&LfwRrfR!
7`IF>g`!_~n^*&IDi?t85+ERdZL&gLq=?1*pHWcu3GthN%2%riAyL1<wJ((R8qFXU`}r(mo%C}2#K80~*Uv>xY<&RSE{=>iS&kn7
yY=KfL(zU}<srJ}F5ZOApp5=tGsu=1HoGkQd`MZCHD3%$nr6N}3b0B$f`Ay9?+*}z7?}_uj+qSBSkdExM!;j;1drH3ZTEQ~7>fG+
0rE$#;Y46H%XsJ*m?DO{)Dl6z2aQ;j<wUyHa29Nn&~X!<LfwS%ZAfsVsM9<B`v4JWptYSpnP|IZ6ix*hEpe;te>x!(ww41`sl;i%
LnbVigW?^;i!P7airqBiCC;rJ=G<gMrkV@bklm%4n@J-B`cUUa+QB#%SzBI>DAsNME3^pEJ=;61o0DOpv=~%H#PI<K#CS3^!%&(o
ux$^rw*1NZjueQ7#r&RDr$wQHDaH`uj%jRw^iXotSA8h1VubG&H5&CJL1|MpP){xHBgO;}VN^7Y>q}xw63>dG+D0vDhn2PP2>y4h
LAMqia5({zT4IWIr2k$fDKyMwl2)|#XZNS#6ZNb=IG&YW1;(Lf^%vu7{inin@88e*Z}sPL_2=IJexjKsX>r!ST(-1pccqd_u@V;g
ApXa3#>(a=Y*GN#ECPP5{0-4C=Errl7uHRKTL=InRB|T+$oZQ-AJ4|l6tXWgp@3;c`au<3vl`V_S4tGcPcH(MEyZ@mz909XM1^M;
R<2mQy5}dlGtaE>Y;q3~mRqx)%>m`?v!#YZS$0iQ439`K+aH5+aI$IA5i|yZ?h<VP)ty~=IQC2$Dx<0J07Y5>?!J49Q*V)F(Tsj6
HGmiACON<W!fjJ)j&RLXg^FUbrVgn+49FHalfCG4Z)g+OkD)xY3zGgd8zSm#Oamtc1Zj+^ww-Jx%}o+C^kuXwHe=>ec~nxX<8xE@
6mXSW^*uNX{?CgNK3UiOG4s5WUMoin#ffsiNHg#Xjs@H+E^uOwn#;N@{`IOdgqy&0dAIZ}q`Js#qu#?}pKp~KgR;nDA@?SUu*G`e
rh3tZ?%;&@z+B;Cg0-}bE(maB7ZRviTCRn~Zd#GH+#YVSh*I1{tSnOfMcPAsUKpi`I|5VP)xc=8c@r@N8dLEbpt7hxLbuRr5|l!j
68}9&bD0`g)F((qrqE$l$!OsN6CjA3l=P%pqfU#q@z9GjjVs2nl3TT_^i^%4+4oe}QrUM;Em<pIV3o$8*B@w=J<Cn2*k{B8HJ90V
R-HZY!aruxR(fYe)&QvMM`&He1MGU+G*;kQ3+bDmZ*OQ9Nmo@`soeGKYk~>V9AE(|<slM)<+5hhtYFDb0z#wIe35rV-e8sdxskb&
b)Bvw#gjR1xZLTa{q#Yu?wrh=p=pGL;pOX&?3PSu;j1FT!LD)EwPMfh#PJL=qCI+bk7E#el<Q#bzquNe;!HyE5VRY{L*`Bf6NtOE
!eA<O0Zv2}nL~x5(~4IL544GrV?lpxPpM*1`k!K4(ibdlmOMU|SOp1M8enW*vQnoy+a|%Y)H~S{KoW+BZp(5bFz`O^LJgF+S>_7d
2LXhKxNbM%huA2qNPRift16a90}hCmiGu#xqjg@W<_Qo4JfK`^hf=gT=;&LIRIV|=_L)WiX`r-8HDL95-X~AfQK<}0zVJU3S%@_P
wOERp3R5GAOR4}6OVyt-S(lo*fh!V|_?jztK33%>8`=3G41Ixys7A^2P_=y<E`y4|a=#~twh#3#=#UWr#wPwCIzwOo0CHp^e08=e
J;NWst8B%eu-&dC5~+rGR2LjG2hP8|-_B}vwP%JJ7|5>HGa$3vQBKE1=_dTJ<MmZZK*wZ(oR4x{m0VbNnj(d(xJMyS4Y1|(BRKXC
yu@rujRZ#D#|*)a_DTR_{E=(Uw7QNXT5v~XCxN7nM3H-MBWGQKlDX*>)I3nvp==py?XWK_W1s=RP!5~jrjM`$NY<o$*Z_R%Y}jC3
ntKr;L*b?dF}jfPlKKV=R5x>xEf=+BvQ??GnPX6y_Gx&p(w+c!cn3Sxt)HItx7`KS!>K~&fjGw%k?a)In)Q=68*~e4oT&jZP$b=4
^i!bd>!29vEJ*V|rK!?fSh<l#bjcxvE>pZ|e5MP%C^3=MOzY!*Be4wy5B<4u%86TuCO+0v8Y=THJ>jl~!ds^Wh;hX*I!2-jgcZ!8
W0RMX2$l7};4tjuzbt_FGlOqP5I<^*!+16vGna{F*e4k-o{w{}ThYqc9Lki6+TjHa^A^|5l=xh1i{^{Dlx3Y6iX*N1qVJrhinx9G
2)J`*PKsSz^|@q_o%4@;l3IOogugY3Cg4A*qw3VC(DyHyQ$6_>Z2he$tx=~+K{ZmI5Bh`}^3V5TjoPY|j%_+!f-<0U9CJ;P;(-#Y
<PGOx|7L^8XcZ6^(cG9rC`YBwu`^NT-~jS`x3vO-@jbMUC|%F*P%YE=5vs5gd4>m8Ghjb>U!(Z8FFbdlN0cM5vkFnESA34-2eg^}
3uvb)jE82ykpmyw4SEAz+W_s0zXKUMfejK!9!`z3ZGeUW+#fVfk;@E4Ii2{D`lANgu>-=e2N61=93|Bz@&C7tkuE&#lD*RHlHV`&
_#(x9G?MRNe@AU1VAe!pYn82Maj|k<UlAzNb=tRQEbn6iZnJ5)Slox}1TT2YdUlsfz3*l-7pkwI=Yg+(pIlPoFQBLjG`h^mn$vpe
>iY+W%dwD*%g#jVToXH+vK9ISQ1aQnId)J{y->`ZO8i{g9i%%c-NXdE!md|gTivF5sltTwc5xMEV{0jnv)EA6zuBCC+QHQ9)oM8`
zLEy;LK!_g8SkvuFK-nxx|H-<g)A<`JO#_75Rt_`vsFCD*a4x=e+LIMI}jB<BB}NaM&DA~DTD1md@GomQ+*YdD)0r&#tu7dUw^_D
@=H6+;TFpkBUExvt=NHNtg?3tZEwML@h3QsgSrB5{OIXzcCFKQkSp4X@E0>u*KY+P7UH%pu0Yqf4v8WKrAw9l!etgK`%Rd^62<l>
Zo$MB^m-+S(Z23Ux#i)V&7i|O6c_R<MW&)`f5H+fMZ$~nAYJb2Ld1vX?N0=b=+-YwEFByp;;8E15<88fWoU<t_wKJzsiFF7lhdGR
hkQ|Q1D8?`W>u14w5luwooM~YORE^w-Bp0Kl8#I70<}FzLu+$p*}<ZcPf=0cqDsL~77Y*tYEE?|>U4`#x+p0*T}TKw8YmODQH@%)
#KaC0V!lRrR}uZ_lt>UPx#SVh00Am~E`#L>da;!;i%iRcHxj<6ZxV&YQu14sN`Rg$Ovzg_V?lkgiH*EKKdENkB7;k?*sY}DX{l>8
MH8yBt_viUKHYnog>|;U3uu{pH!gIlfitb=%34yXPcH~jHWvXd_KYgqk9?zWUZltcRZ4`lIvSJ!SM{9%9#V2^QGRj`kCDRw+S@7s
*U#BGSPY{D4F=R_>1KcckLzIpiJ77$K6b*pQVmpWZ>q8TgF|MZe{uob>z*6Z3&&3xiVUME2wMoAu4<zel`Mx6eG3wmN4_m2Yw;?#
xP}$;UAh>nQTj)o<7!~iUbT{2jp-?0nN%2t-dQ7ALn*Zdu?4^<c?i|F=@uGQ+q%>&7l=e?7qoq5pnbMeBprwjy?{v^AVvQhWcz2o
jlZ@z6x2Jik#(m^PXC3B*AJXb6!oV;;}3)N{x=NP^~+%G^&bH2wZ9noh04Is#hA~ji-FYd&rJvk0bqi{lyCpZ^`ED3DIwA@sGN<r
_{FyWNM;QSxJ0$a3SYW3;|8k{1c$O@w|;Bqoj50%>>AvTfZ9#XQ%Mf!_D~PJ16fHmwC1$gQVIgRJ*%6cA;L_cdzg(Tpt~f{-CVi~
(Db@J_D%(QHe^iUZbUIl-++R3H^4$c_G-|(O*dVH4EDDdV>Q5Xr9o2-drwjG0ehcr;!%gUw+(ww!9ak$uL?X6nl<U9bhcko_>Mj&
lIvh+u`chFV4K;hq`0`Ea`Nh~f$v!!@V&*%>rAGKc?smZt5BZ6gnI9EK79cMNRZY&6ZyW!-9zAR>$S5LwHrBf`V+3*`#50^lCG;r
;4P_VD{yY<vJvOrPQhZ~b!r-LubA?%fr@x|+GB6lltQB1_RU)Txcd$@$=fu_-K5#IsKa8o+d~z2chX!pxD(AFcUN4Da8y(`V%#F?
5#v_yz|?F_gj?a`W`7Jq)tx=w6YF-9MqmS5Dv5O9xYn^Du*M7kZUNQE4R(e6z`B=&DpU4*CDv`hP<TE{L=x4mMyz4Dm3yw7K<DAx
SBOIe|5^lHBHgvR)dLU0mmsKnx^BNS?<1}$@$G9J5$Z4v=_#TzS-+*O*s-!A>LMj216hxcOgXXctL3aR#jun5ih{%OU~f4b70sQx
0vP4%EJ%wmddjsI@V#vZQF~{B4x-&ELM7ULvQY%=ld|7NyY>8pc30!tM7y7gVOGh5Iqn4jXy2811JUj)xl5tlV!RRJRzN_EdnvOH
z~!Szk8pQaeXu}o)itWHe#rO&=DuH)TY4Boxm_Y5lzS%1twMUB+~V=FO}e3R^kG}Z#y7iOw1l~vUOLfjVFg0Bm-DxRv|T?x&}{Z~
Ty*_CYN@0<Dkyup*CK-XWlWm!ULx5p!0#0K)aURpdt%zXIzRdPP7ug$I~7lmLC8vcR$SO{gXo%&cD14*w3=PcURbPTm>8h;Old+C
%FD828Y@vHfLm}e0PZDe3}Ce%w_n&NFGNuHwB4omeq5bTAKk21f*>WK?&{<hvF=#bRCz#<&qu|2W=S|g+>${A!kvd#UsCsTAi`ag
geAhQe25WlXFEIBY*%J*JxT4|1+6f5tnBKpD14YH9#wb<;@*~k0mO}l3lHMHiI4;09zp~Jai6KlO^AEA%zzL#V2F|!cdB9$<8H@l
n8LWT{V_4_BaY4=FzzFKQ5g5K7zr_Mbn5zI+)(+lVk8o@UNVubpRQ*oumGx~J2eo$E+*Mxs3(wJtu{&|dnn2$l5JgOBiW*?QdwTo
cto<NY8OEdPJtg){wv!^B-=#!0X}3CTR~8^Q_+O7n``+2WqVUVLrExmyWb|cOl~1hU9<5}?JjqKsCHF}8PV(13uH3Ui1ni6p}DNh
{a_4aYss(d&(_BSvR#u8p&=Di5Y!H@r6;Jpv{Vt)?k8oqnAsQDjdYuH<U<kncqC2=*5Be!!Co2`DI+J-oX|~NxAsK1F|tNN+!6YY
SIe0tlPbS3ZcW;*g#v|br>;=T=|@021?q@sA4|0p(LTzT62{KCC>+~7QR3L!W#+`OJr`9zS?|NKbNUg-j-_WkvRF<s;n?fAF&5j`
T9KOdQ!c9<nRfpZcHK;r`tPu7bJd7lhu2;byN-dIJJjr+iCxF?<DY}*aU5C`y9NtwBzE1ZNqy{kH_V)1E5EnH9v%RyHGq!lQUn#B
B}#Te*+XsI1Z7WGU=zxo7DWV<jb?A_VcE;&_QJB?4xCLVRxa5e=GXzjKJGjM1bcR)xwLs&g2P8bL7XxXEXYuI-q>buYa`o-><S%~
FLV9i+|68R;N1CWse$@_-_$o(C*)e=9s-2GvlYkXi(ba4=~pLej*LuxtFuXnF9sZH>l5BiVI)5YSY;=_*kZg0{vvLEO~Sn>DbLG-
)MEa9F#}}o3nrE8UV&3*rsq;ozz4l(2H*#ZB+M@qU5XK3CJ;q)6#(rPRD_w43=_UsS-Ga4VC@#UV^M)sWeh};muSHRjHi)Y#&1TD
%HX3_ltEm0E#tyS+jj{mF1V#wpKC(FXq9~u3O<Gd3&p`|g1>OG1kIJDp(p?r;lG$-M2NduaS$MO_m>6l#oihLV(?oY_zTzbJ}7s$
X80Evr!;R@fxL;OMi*38A?AJ(m`y(9s%&n$46~7rQw`0@fvx)itF?WBRhUxkP}s~Lpm~Z)Ylx)wbsm%&=3pjz3YXrvDv2-#Il((P
38f-nQ{MrUYarKW^slq0!+h{53W|CnrhQAeYoQMhbcaiVq@Wj{1WCh_G5S2HGw7oYik<5D5hcB1nxYX{cq_g%ilvDUzbcL4F%~(g
HDh3up+)`#3y~Wd0y6a)LBteEy`Cs(yKaV9$(9psa-kq<7jHA<5={}(@gH<TZV8f(E<}VNDO5W28}LQ0N~j2oHana|Mq_=gE5Xoe
5(dFgBw<>Dq1iTfp?y!x0R4msC67NMqvkgf8C~LM5f}wmt0w%3Vwd^w&nb0l!kid>f=nw>Ud?re&aE37h0{KcAx}Ji(V-TE@`oF%
F6h&uV%h*~LqMd&2qkHo!sA6v+Nmyr3(B+G^Af_d3zhtdk%H5ppA6}adIzqsz?OxYZp=@e67JGiK0j8|QnL7$JpzgW5`osbH7ua9
Jm?bygGSsI<YvM8)g8F+m3{*&Q<GE(tmzhCH7a~+_a`V-F(GiVpJ|hp%VIB)6ZdU27f4GHy0=&n3ISa`pToYKOLcmS9d*(upqtxK
1?M6@R{o)}4Ljx<wPs(NUDjWq&@Ql}lW~<@Y}@?<PHcP#jTcaNasS$6w~pWDHR~V1U@fPK@Rs`*rt^<t!b!!1|C!W5Q?u*rgR}mk
#89kqI4RdUjVc57`2+J=HPmQY1qWp$I$Zyj`5g09GKX+hJ;%rwEE%t`OrV+hypDxc<L2#-d}O{__PK#g0R3HTMOIrGv(D<@!Ej-@
;Y}5&3ktPJ-Xe3#+i3_~uNz9BOr*HKF5KJhCX(^EhdVlgs_b&u&sKpo5TT*kh%R5v_`&%&*+rECD-2W!V@-wYP{okK9%U-Uwd%<5
Uu)I@Ha*rT7`e%IR%*hCDo&c6PB}>hyr^za#1QKMybU#4#8rxm2Re?~Y``SsDt0EJ^aa%LA9s~*TpQh!5&o3gEEWhBn76e^0WYc!
1^gyz7L1L^O<2XMm?4AAk`&zj97{2=vAD{vKB*uM%hOGC256*+<}k@`l1Wx*k!<N?KbCg8EbU1d4Bm!XSW(uNTWY06jJKqI5-Nv=
A!M`#)|+MT0?Q__x?+jmEWvYb0(+5QYNHStVPdkX=QR3TMf^iKi_|?(zS6ChfL#6&rMa1<yvej^0)LO$x|=n6{5hJqH<_tZRqxDA
D)90Plwo09hw!T_Er8go$*n;fhM`dk?>wwA{o>oD@<^t147jJFP(Fr{p}MKgI+#LJ5~~mbahj!eipvSD#po1Ww-PB5;X5oklP<NU
Qi4n0D{2ClRz38d|A<vdmUNT69$wZ*wOUa6`M6M&N(oKq4q{l5PZ6__zAfmu9rpmn^7&D9ZDskqGANa8=8H+vNXTdlq*_t8!9r4>
rHTMY<xdqUGmE*j!q?$WKFA%qkq;Y?+m0I;q!esbK@|L!&vx&e)>2wD#v?+GS|7Jr`F%8uNs={6FTDy;j7~mt1FR)=1WD1=Ct|Ra
QEE_=%Y@m;;@<|vxF$(}NdlMwWp=W5s~jjiTB91AkDEdWty`M4P*Ayj>CnaE2aEL>LXyGHc9Svnh*di77)>Q%`aB_5tI|TrsjDeg
V?mnLU^nS8+C*00Kir_&S>E*_%20D2!!ikbf2`=rlEBvoN5DK{YO|j4GW9q37gnAC{i;o;0g*WpLe&&@CYr3=8dyfo0V13;CmQtv
#}eD5rpWS1AYrNT4FnFJ2<ul_)d~fJbw*lapb03LwXy8tdcn!lH5TNFAkC%&RwcM8Do)fmuYoMlrouiX{Q<g}BRyG3o!G2sy{O2(
V)=Bi^OuS(`v7M{*^Q3MW?cZ&M1s>%B)lI0TRvIRbKeQkTe`dF2wVEBqr#xcR$MwZ%6k!yNyZ1BinQlCg@v^wsqatOvnHgwB-sHu
!OxOlL5BbVNFHJ|R~FE#`UtDcQoG+y@f;_eItp)52c&Ny4JfWRC0vTkddG4!x<v5M$Pd&ZYt{me?NeGhoeDfv;YUZ|?5Jv-+ZX$-
p5f~xMCr6J07pEdoqdeHcsFL%wRpQkS+{Dp)SkIqOW`svZaw=h$>O6;cu1;oqB?|5LM%t`_+n&=b`5AG=7GBp74lsoU{j(Po=I0W
aUd-K7*%=^pmJ%v4#4<BQ4QuPYDM(-3wKGn6YyGH*%sTVf00bZWM3k0wvVXK19j9>O%DgFn$_)Yu*aQfQUmgFip7B&f24^wke_OT
3XvE1EQ`-W5iDN18U|6v;$$PCqe|34b!Y3efk@a?&olw^G^@-(Af?H}SI-&u3#}A6n%OkwwFCt@z?9g|PB>ClxKz;+FPm#yR*xYn
akD`}^1UU>J&Hv>JLU8w7YeAY7&HdKeq=>*HYmkIs%~O}YOL+fsVqyih$_lZ`&9+>VI#i-T7~Jxc(?BTPH6XLxhjj8%PU=#Y*=hl
++%&QTRW6w6()!AbQN!!N4WLcNh35oQdn)<5}c}%E+(DOwuCgnW$I<z!d+siu!r+#xzot9N{q@ThCtLdk&Vhbb~-DK$1+`y!ro#y
R${V-TN;(y4QY{l+>IScbja9KeHMn;Q$l43{O&QN($6y^3oVJNRiYQ;x&&ST_9)3htVioGDOPAnn5e;JS6RjEAe!vzPgoN6zDF*2
FNpwD*TpZTB@Lrtjaef0EcV>JHFvOFPieLbC;&@2fr1zZf+tzKQ+Edc?3-$47!{YX2)fLXib$dpg;^$&Q>1W)z(G&8GwtUnp;z`=
a0><uad!qqHkU}6e?yrG-72L`Y`qp^x~t*E5>{1zFJz>yVGpdPc8nKWXk34%v(KJRhxk(?4Fnt&Pb})mWfVi96-9iD6+TP;daNz%
t*iP?uK3D?FJ`<{r~@r(2wCda>_Jim<j}jEhJ^;3#HyfgQ5>s?(7mvhw`)rFpvKSjwJgeC=`4#HINpw_q!@QGrKU<9pv#%GUV}+A
(=7+98MomXHl)|sAdwFcu68a3jI{%X!Z>bKeA$xxxR4cT!@8tvM^>bAHH*{~CD0e?5<{$ug;s)!a2I4rw$CxC#o#&4q_N4tlPv-S
lreoQPE>49YE9}$?9)Ak?#@O9z2Tk7*3@eB!LAg7DB}5HDJyy<lgP6gcR*(k$kcUn5LSZfUAudqZ);HHUXuwT(cL7x*g;irad(kP
;V6wp`2RKsu`~c1)1fBimb^VvgJw<Y?fStXlC^mE;yQetVVU$=ny;6F@^bPa(ay#mI`HN_T6u7H=7w}M3gAjnXF(+zv`=lrw={d6
GA^_F-5r(<`(41~pFHv<Y%bJbD!1xyG1%8+XS)BG!iw_Ft!BTA($Liq@+uT1TiS*jE%~m6xF@_F4Hw8kL)k<-u=Z{iwcwa^%atuC
yg(pCjb0kxqy`DQl?>Zr2+G0r(0QQb;fXHQXJfVye2LS@`m)1`ZO`fitMq2nBv|;tVpCH$C|VG8-X?7?1`FbhEjXub6<<FfyJRgx
+zv8VI@lx_><`$VNVc02&DE55N;KOfFZP|5IijE2q$0QI<~Gy0De7{huC~b0J8D%61sbp<#OOoDz1QYzIaK!6kb&OIF-*Ql$98T7
Uh-C)vLx^#rK<%H2-?`XebH3>EI_)RPJtlj4p|V<2-yu(nyF|V4XLc=<00)HtJ?BsFn7n^K8Ql$d3YO(;ntu<%h=QYUYVDmc3t~f
$^&obkBn#TOA7%>LA(GX&Pc1Vp_RlT!N(fSUDu5$pC6=pzu#GBWA@+XVEZ2c@A0D+a_3tA3sBqLSoG66|H6hgqfb}Y#_wm@Be?*q
1sx(k+y4pcUxf<j1_=`9{DHgwOom3w0Wp%XLUonVle*;)jBvLiFu>hsnhPDFl?%C;pcUY~6ovrsMvm(N-e{$kIJfdIM7LAD11TpV
y^VNNa_|uCbc5Rv9vDWqp{KtR-o6GmD%#=+@faV8m#{(5Fq|QvyBX-d<9wTgNm2s}($eMW0<v7qj0;^Wk#4L1cJ#(=59wC<0g&z^
rYMl^YYsINQo_H1bgvAl5rce@?vqIO5#NtUw@Ms<bPvg45$RTlLZsUj6+pME+s+o~o+<95M)}oyWL-|RA|f1^2Xs5_PoUe9e~5Lw
mA%5mOR?%0)d387*C$$qFSLZbEeUg|)9Q5aC#!UxQY;W}_3tI(ZKs3X>slh-l1QK}z4A8TfjJ@oUC+7yOR3mun7gZJceBgKO=!Cr
+6F4qjBHm??g?$HT$<3fg*zG<Oo?sp(h}R|pa-_ym190^*UMPw$jg!dFeFiS%Ks{km11K_IQwv%5YBd!Ai&u}rD}w;RZ2oQyIJ@H
{j;Qt0TA2dyUI>k+Eh4TJ~IYklea)byGd0-i1rk5Oo+A{mqGnc1zH5Rm6s&Cjc`}eJ(8SID>8K1*apMzyHUd1_D`#G8uJ0%T^&XV
a1V8P!?5{?PcMYK`qmH1%_VsR!j)vdg>hRv8CZ{d+mpnzEe}F@X@Rr=xy>6Ov@JPxs4|G1%Qo~PSrFvjZkk?MdMAuk(Ds;L*^X@y
5J20~&w%qTmL{R?>O>3?Z9K`9koFcgl90Bk&KUcy7lBKw(4UaD>!Sr}kCl+NA9Z89IE(c%h3ahrAMFRnRwG{G*h*y($DT?a3UNyq
yM7yzSppfWzSWP2V-KHl<4Git4NO}{Cgt*rZcB57(?>Wo;g{7PyuH+tj-a+WPqS&ed$f~ikWhAfw<VN4Zhi2zVDrm~@WYE931!>7
63Sj*D7&~<8N4L-GZV2#ONodr31KS<M+|$baFZDJ{lT!qjgejl`lI&K6T6-(xzAW6&3%qV?IwtwXD5j5j#L7%1z!oownCM#v`018
DT!wvH?)i|Tep*V_MZMa$`nMp7ox4CD-mtC$eb+xd5E^pPDJ~t<+2d%)%HWQRrYN}TaBlMXd9_jt2`mkK(u?-<S=R}W<V3tR;?i+
?XZ>W3uzBkHW1R@xv)|PRcc>^v}5`5x4KY~{%~w7feFVx)^!q&y;Ynb9J{&C9C7Tf0!iW6D6E?g$L__rIB@La5~)An*uxoY){GtD
kHWEs6Z6Ee(Wv(%1dYBt*-@<%{8U>qzV|BjWmqKmD3To}?Cd`803_^L6N2ulwI&2T<(?CQu5Lk!(06`uXONn-O+39P23^J4BL;0g
CF)l{lC}pS`6IuDaP&$ry6TP%Mk_&2Fxt|^mj$|VXMjf2MK&63DSji+My4k<1Y07|ZWvNqDmtla`E++P)YhmcOlQM3_caDrwz+E=
xqqT%aw*&v!X2+)E5T?t)&Ukhg}@4no@PMTnTq>VI34bbQkb}2+5Kgvh9*=CQYn%Rp48D(2sDVr%XH|&X3e6INf^V*ujCf%X%T{M
7Pln??G&{jXuEpk4!dfDaI}ntc#$>fo>WSh#+5<nDK{(Ox#}i)GG0RY!qcw72Ryw@u!J1OdNu5*T09S*-i8o>PdC#ul|uYN)z?+u
mD;J}VbxcC%!O6&`~}b}8xn!lQsxp^eNDn5SZzZ>uo~f2g4Jm|h)}mS+WH|%-t|SOjRX^+&YE}RiNvs2Xmu}of*5zzko13`)ev*6
{}Z&@_18qJ&vHLr7M`j<j?n6DUfrf3wU7{^)$9Aw0BKZEF~h5C+6d8VH!2od{b~}AItZ6$t_s|<J6$S`TCw_o>nei=J=9MER-N1r
Jr07{$LR}!*eBs_&>9l=mR8gHg4okV-vqI{0zQJ+P&nLQ<a(TkT+f8P5kzIPVydeO{X#4ku55mCv$U1mysk#E3$0kLIiBprG8FYJ
bep|OM?;gE;HqHoK>=yOJ)Pc>$m0vKVJimkr(}1$qx;bB5t$6d8>_Q$PSNmUG2^lJ1ABTbm7OjKL>-C9uP*s+L;GyJ<8~=aq9M8$
sI5qHX>~Tq6qb!%G4JmLxg}J%C^w0IK!W;V>iw*-#O3ov7mVRIb;)Y%{(#&^NiB5NB}s^8u^~xQ5!PZjJAFn3w9WDgh-i-!Q3zd}
Yz5T{wo;fpqRXL74)P3c^0gqZzK>%~%Ah!I9N-ZSrwImyS8@lk>BAvuXLvhb0^*1PqXa~88fXxbwmi(3uVgy5F<TTWET%N8e?f|>
(t%J}KURHVtxjBsD}K+zNR(Sxo_NeHWD*LR>DOp4oVwP`QAVDjcNYpP&!8&nh3ZQyDlKZB7lWE;9NF9si3y0zizuS862s)GHb&+j
#&QpEBp_6qy=MJ3SYJ~zH_jR$m{3XB0_Ff`#kmEHGOK-{`ZHy!7ow)HBu*NjS<+G^ZS25}SDPg?X@PW*<|Ta`SD`GVis4(IOhMG@
v>$7^*Uqd1g+TjDK^#{hOw8-k{1fDxygVUV14f(~h-$L;WL=oXEKw9^l$B{Hro_)Bu|s`rvFD)k0Vs8t%iqFF@t~)}9V73hAZoX8
28v+As%w3i#GS9x4#b^J9GvXFZv7&ZHjlI_Bt_NXOQVK?rB=mZRQC;KCzkZEn4Oq2(-sI4iXX<MCCjwMWMAm<O;t=MB+BEPEOfNI
FH^y0s3%hx;W4z#U;r<53WIGjmv?|_NfV374R;Gzi}iFha~n`}u-5>mt((q-LKbA}@5-#lSSEe5F#le|?oB#nGqV=43L9O=P^^ki
7n@Sv(_f|nOuCkt3fzFM6SzWN0PM@d?dfvc!XrvSy{5kga7`}>N&tX-#!GHYi9;~CF;;Qb1q(@$!^`XjNT&J(&VMSOAj%n4Skyu{
Nq7YQ1e5Xj0sub@>rbI=q*F-j){*ZO`kU6mXAWdG4|(K3(Ehw-4g`&YoDe|(=fp83^`?9d_L2&pR3|)CDb*}lbWrog$UU`;4T=zB
JZoiPr^r|-UPdIIvL92}yY7;(MV0$1&mD;j5K)!EByHAe6-t~OCw5V-XbSdX`>-m>F=bR%acZQZ`$Kg)MNL+Arc>ZN)J&$t6V&5G
4@Wel)$c*37#={I;I!RoC=8&hhb{o^(6`ho7G>_c<Xjip^*{kk2Y@kbt{p+S<Z!j!+LGt<*MM8JO!Po-e7ar*Z5&a}tKR^V>}njk
0H<0xIJT*eBYU_}s(9?jL(RTVyG-m2HC>azSQrn)cgJR>63AqJDW-96-xL#I(xc99Y#ynGZ|JL6|6V*^1r;tg!b-X!tMT`_r!76{
u+wTg<j>gd!DO7;*bcY$zlya#Rh})4@1J9i{iD1y`#<HLekA9aZ~T5F)rib3t@iU#`z_Jfe@T2v!7M-O|CW)uzZt3D+nK{E%<N`0
|C&qt_eZ9l(RD+0uz}>~lvMk>3XE8DB`Qc+txQAxZd1EUK{!s}PUE!y-IW*8nnvdasY_#~mtlG{cngLtQL8REbh5jt$-y5r^=Pb2
5bC<wymq^Lq!$Es98y?7VR->5sPMVdf2FcQwZzU4A+W1Qff7?_n&u2t&z^_kqFX>1Z&zA6Km;vq16>;9Yn`FCB?eFxY1!P5OMMZd
peuv*b-HmVfPuy_0cwa&!;V+-g%JX5%Q-+Ab&IVDlv^bwC^Ld#<t9X&B$@yXaMMZg)I|<wDaLg3stOU!qxM~hIHvPc)oqRkdq_)`
5ehxwk?PMEJ!RaD>!Z%?aM-&@-6(aB=dG4rAVqg~Orn~xP!mRULRUa#6jQHru@OG;*$Fm4I!@vJG_DTL!E(?D!hv~0-FOoh&E~}v
L9Ca>EdR%{Xj0!*l^r)BKDU*%!nl&OJTPymOrv>T75cWR5>X^WPf|0#0J&6`WH8LscViGQfmt+<(hGusan;RGcxKbzJaC?r`8#ZR
prVZGgbVsHHU(5DG!Pqu@+KmNobjL=AWq?t@C$%BW%t;*kw?0aSmLKQn;?>{D@M|#7!p%4D2r}I8P*GosYrL8^^wi8KdieK8GtPg
B>O`lTj|~doz@yyG3eycRW{vHrV^wRxD6_tV*@Bvm?I|tNPN4(nV%Z46#Z$-<r?gMqk0W#Y|j+^Y12wSgRK&!^aDResVeFy`=lsK
?-sR(%8k+&g)I|lfa|NO0G_10Qv-EtTHBs71CsigR1#E|NeV8>oDtu#OgtSR9mOpaxCyC5C2FLvA(0-odQ?o%=*TT+?>T3*1v;B*
9MDh5-5;q3phO${r;2mm;Jq{<QpjL{3b`^(^n~SiR#~BT8~B@!d7yLKtZW9uE(46xb6q&q5{lDDluXS`l6#9c$Q-yoJdnUoHFp5W
UX=hnL~WI9LO`aXhrtH7rW8Oh$^!9-o?Hyk)eDpzA)ODRL9+?(bX(O(1T88wB-ocx2Scs#bYiIPr}Z9Zc7lktMk=^t|GILX4320D
aIvg&gMu|@hrs2skPLt|r-ZsS?y1eRyuDCI?%Ytkb)|zgF=%C#z*STVh!l2ZdpkSBO1HI>#3wdsr`dFc0jQhKr9k;xMzXU>mU?-2
@|jH9hbOM&75!@&&#vz0+PcYL?~?nNDQ%M%!p=i(U=TZSE0xJYBEm&w9kwo9c`bpcL7QrL480*XJmYo)=|=T`9lm8(AzX(koK^rj
m_5b1JO?ULJGU{VRgQ5;A3MH|MQ(OB!<@)m>ldg#9<s}^!z_eyYLu%kx%3{&A1NmVvkKy<&xy25`2RX7b^X+NuCql#(KPRrmYP*s
H;^+#+uSBz34C&`RQ-}Qk$Ei0MIS}kgSy76sZ4G_iwu3ydR9_EUR8a<LDW`=f!lYdmVxSagVTe<yC}j$+c7X-kMT;lS19a}uunW4
;{pH_Qn7pN_P7^Ay(g-hSW^K^g%1t&KDzcZMPy}u2_4Dgq7CYL6sh@R2~vV#Tqe&{`ANBm<y;d<q*63t!*VsJhA1+IV#_v`qq*{d
JZxv4um)teNqA^(nnmZws^$P7-H?;8l{=!LqjsC$9(YaFsieAOwuwTW-6alKr~1=Y?^Y%}<7B@WrjR_EAu$9_N=>1YHLR%(Q(M>5
lpf9oK{C$r2`s7ls#l~A!lClkOtl1yXtI{uwbEGbHkI&QcaLdTT*!b#NPUI>^Gi4*nr1}-c2%_hkL;miUogr}dswBoUJKfCJ6W}W
DqVkz4vsMhW>Te1357Ed!{Q{GX%%OXrkCMTbU}A=1^j8-o5hak0)5e-`51<oc*%8`A&n_^jod+tM)^KMoi<6tGpBjiof;W!KWKAI
9|(M$q*J4@L3uRmo#5w1K=Xwz)fS4_WyHz;(tHMNse?@U;+0FiBLz{~fDx9ghUkGxrp+SuScf^QlgfzQ;3viR&D~yNXpDsTTt8@t
&oGXrvJp-qJkwn2#gZmJL3C00eh)y-k||%5`g03kfjZ+Fp^0@S9GRZb4dj4#@?U%QNFsLAjx#r#mE$J4?|OcB?#~X~_sXo0j)BIQ
()tf$wln!GSY|X6a#564jn_;PS&l&!@DdEtk-L_u%1wP~t)^?MGyF8FQs`Uhd4yM!nHf+IYIeigWO6(hW;bI`=(O$nh7I@Avm5eh
)5#RH8eH2*4>E?;1YxRR<da0wLctMvUBxv`o8Gc-6{~~Md=TrZ9}U)T`LZzxz!%iHxRyKHg?`9WO%Y=obr6E9LCU-4k|U0>=JsK!
pDY9zdM^K<i|MK*EEmVf7)#LwWGwpbHf*5uHNPhi)V9_1QLi2$<<d5|hQ%$%KyMcK7Y`45tvWsoocJ~We_`jA<+iQ^(Fx^)ZxDmK
bHAzwWOvp{k}oTE+mb9(BsQw*An|azsEH}Vbyxt_Q(@nKxP2}A5?wZ*>wCZK46`r>tFBO=4$|7OvJ$eqa)Hw)2PX^KQ#7C29v-vi
rI_ji!`AY1!X#uVr1N<U;GruPo?$7y_tBig3*}^WN8XPImSNku0MIJq&egTC8OiL8!%IRd<&Lgnm4y@K`|xmzJPdbcLLfj3Ha%uB
&~HTt`sEkF&QiA*xQrEmgUQ%%bvM~b<9!<JNYYuBEtt~84yB|${CSg|1Uj{tAN3*+GzJ@*WgG=+EO)9drV8oqMp<@Q*}x|ZK2P3|
lbYTDmH#p7Z?Iyq84ofx#xzHLCY!K7)~lW|A#Lmq-&oH?PjXN<-C_8KT8B@b^*MaZ+Q#zd9Z*7_$8%+ttqpmZ>9ZMN9J(_lBN>Lj
#Q<8<>h~bC1B+dKj6&TsS|`T%X^8}^O?&-zk<>Aq^?OnhD*YbO==Xem8sa%oyK<#?HWt+v-k=GZev`=>mG4o>%T+VIU@>xE#{z-^
EKLmpE|Jf>ZEuj~^0Ev%ueIaGV^r&wy*5yZZn9iP7n^`i(3~yRe-)fXXBB{OP2Z9F3{0YD^QWUAbhnB_ZBPZ7+GEVtyB4CM3=kKC
nzC}`-wYk^5>Q2tF|?LyU}gvix{$abJL{|c#H@4-9{{nZq9|ah^}?EHn>S3^NMm`t>mdR5vE?+gUsC(RZU(8YgKb<}<|1_8Jl97_
f06AoL#t`s$fL0ZQGX3V=utCzprscxO8+@Xr}Vl3i#X?d0%S7CL9argzyhCWoT_(!lflB{@&?x5%X<liI(0(|bWe?=@<y;_YHMEn
Y~YHMA|_af4~+#uN$*u*G#Vv<YMcnPO~G8&8`JH-(d6jt!$%El`u{PX(`AJYDo}RS525v1s)I#mGV}2h!Q79ojbwz9p21~#qz4RI
{60Gn+TeOarvh;uFo#^)z`(0YK+t_|DDEWSJ~v!De>Mco{MK1js$gNnzy4<fUC76esmIkhMjO_21tB_J^tD!eRt%8UsHeZPt;#W;
Oc-<iThO6y`j^P2z^F4L6_|eRFmQcVkM%No7V9^H@Q&${VQ|ssMy8-g-SdSU{}HspO?!a)=iNSO=oJiqCY!hJ@CLm#{Fw)oV(ZH6
)Q+hcBsv+s3Pb_Nx*1yS1|93Vf))bF1JkXI0cRGt-05>J?T_TggY{VW3R3!qutd=0uGhDY>(`FLfgFPw=^c2k-+O#&<b>>RknUER
p28Cf3|V6#Lq5Xw=z+41d!hrS%;(}{bu!R6-I4gcy-7)izUx8P!@J~n8St}v$73wA9rhaPZHx8~=(q0&`mJxlS=!1FPa&Y|zu6Wp
!|N8~$?xj)Zw_WVXz?=`EqptetuGvSeui{(=?E)V`iB%wq9@V1w7uKEq-TFfmNx#<r^JurpAL%9-a+s773kp*<u+*TpXV>+&)YBU
`%eMdvmd3tLp3&qWPYc8=@2j&o4HpPW4lThNww<>`CQ&5<WoBtAfLq*s6@+Ij!EE7hX&enPzIJVT2&5&jM)l~27c{Dd)mptuK8ip
c9i3U*l?Pfy>KX_ng)6fw4bc+YBy>8EYTC;p8OU7_lB#Q6OAzUg?p}VqAn!QB9xA%TAvB`B$pxFn|_!mfV6^pwv!1az@CD8(pnSl
DKinJ<0H8|iJpS`K=i_OIr!h}HUPFVC88qHQ^O~T9&9g*=ygeNnK3Oz0*Kz#&vropqktN~y<sbokm7k4(o@I+`mr2hi2P1R0HW>?
FWa*cjS<UE*27)X#;#b4p5lC7kzl^%QU@F4)e}cxaSHTl`FNDuR(NlCJ^oC6qUfF*?=U(V(=|$Uj**@m!h$MlUjHC^;bD-zsiJtj
_K84GRew@EHKsB_SuKWKVT<8m6c2;FsafY`39A>*Q$v(|!+7r^&l5Z4id9)~<ax4?CC^hq?y}!`nd~hUlrKjF^1$Tf&<yvsZpldu
^s>F7t|78LsWrv+QW7<W>FN>90gLQ8WCM(2=?+M;hZxL4dtTR}nD|R2K2pA=`cy~hPYp<9eEk^m;Z*n)l(&k>K|gOPBP>#j=m_|!
<Cwtj*$KUdS>`feBb#XAMvA(YCs|j>ak;e3Us~3X|H=BdCu`V}(7~Q-DRV;Me-cAAb`J`fVXo@d6lRVoBbJmfoJ&np6s5k7!P|5Z
!>e;gVpy5Y=n<awRa4}X1Ery@tpPNgUcrnSWp?1_vaKnTH-AyYsS@$9?R+naXf0ZXuPCC!DF{n+I9h+vq2!+=hju&*CRgMuFguQs
X6R{34~(kLvRB$D_Zfl13gw_fhG-$wv&9XcZy<{sN-IBb8B63x+w%URM77c+6ILYOOQ;6j6v2hnu{sJ9djX!_thN&_^dO5_@lcC3
aiR0@hzqk7E_Bn#pnyGIT-b^iBJ@@98}J|XSPyon`7+VreA!{#Vu#C~nz#czi+OvcP23j+3hBe%izEtRfh4YO6*ToyVo8i2D3WLm
K1re@vC(o|`-Z|c!XNI75_Q>6^o;Ieib`_=Q;cROQOxyKTM$zmLV60$%>s!-trY}`{&bK;t7}LSSAXGQQ>(Y&p>4xxsij5;!oxXb
4n}x5kAWe_xqRW_TxY-Va9GENf!EF_gokKl+XWBp5kYvkY*u%<O15T9p|;kz10L2fTw0H421$7MOh$A;pl+AG^>d^?8tljp(XQj{
EU?3rB_!El%^Z@;Mz!r49X=z=EOZzuq!S$?Tlx>^(7moghtC;wY<AZ(`$dP(ghzQJSY2;%4>*@#Ntgu>hvp5$h578C>bAm#N^>VJ
JkF~|U4Qu#i3{a&D$6tlpDna#bcsrg3pKw1E;Kb;%uVqBqc~|#?#1F{`Y|x#w5$!fc*zBc6irW2sTw2S(2=rOU_^s*D!9-TxDj1+
oGs|0M#AUev3zy|bWJI)HkLr{sS#(C6(Tv~p0-|NfSg>_V7VDKVWZ!SCRyNsf|#IN!-3tf1Q@EFlSHl;K3-|42p^|vwt|c;EL!94
IvDx%0(m5kL+paYaoA87vxDcRw<^-Wa~UGXGS6-FJ9%x&rVuRY;x4rl=36KULz(>2#bF{z|B0@j1JR-9n?#46rjQ+4%R_cJN(+Ik
rVl&3BVU^(leJFZQn+wfHni#gTRu#?h8Xce<FY{)!1>{Yy2X<bh95!=aclwvM0mdtq0O#{2tP`OS%VN^;5D)&4|nV;VPM(x00x$6
4Pjs}B|<06>n{xSfK)K>z7hqGL4twD9$tij9%&2%U3fmsR=6)0jE^tQZ~X5}KlOM1x5KUx%A_)f1OGdY4P~E+k6!$57x9y^(;CJ9
o{!w^<$v9(Iq<)fa{}?-`&edq&y0MJm;Pz(BjPvRCCGd|XG4JgJtI_q>0j7@iS(~TEo`>VB7tmi^pVj~Hf;z^7s7ZsU^lM;2Sm|(
eL$eKNg#eV?e~MPva5fB$S<x>5?z0FtpoENAKs<Z<rdh(W#`u`2{;S$dGUS%O0jJo$#8X_9J*VDKaGwq-o4zve9$T4>6f5;x|tVZ
VwP@QPw66B(ZgrGlcVtAwFB10g=V)*^rkc0=mm>QUf~A|tLIm!-x$_b*A97DTosp6Bayit(r;{ihAHW`@Zd82#&60IS6>lxh1?=~
X$miK1n&N$oAGVV<_ZIrnD+Vc0d(u_VTQ8|^^)G+;*!koDH#|td#uEuZ?N2Wh~l!KNxK!tMG)uKPDE#*h+~*S5T_{jgQ@Vbq9NJQ
evHg8(bbShq4%-_W}?1h$8ln<uoxgIaIRM|tIkYMt{5-v^0%I>(Yn2MV^-N-*mbNVOE6UH6-lm|*Zbg8nFd!dWAKonfcQdq%=UH{
2Jhd^&S05zZuT2v+V2cv@}#5rC~?x=<{`YFnA2bpmgWRass}xO#%IF}^rD2z|2+A{Xe3oq1p#?(-PMd}?1`0JmM92<qAU~yshOUc
bjVei87ydk)d=!nmUqm>&_uGeBqR%ZUZ(nOQ{G<O!avV%Z5se#iX-y^(xB;%X2GCl{<O(V%+)r0jc?(f)BLsoKBpiLZRw3j4(C5D
i}-ZEh<=UNPzzWxm){Dj#69a}Xb|=hQU!hdm2kBlMqdmpRZ&Y+XCHsNnCQ&nUCMVYU;}B7?r1@wyE`WW(LwmaqL>X9lA|z9Kij2v
7ICWJ-e~-9&VhmFe2~p^uTzPgGD|H}135xl#`eMNpmn?dgl%^&-h=XJ^cB51y3>)~K!>5fM|5e*-IMqQH545f%xY4TULqGb5{RWR
AxMZ>{KefxK_e9_PNTD7y#Nliv#RBWB7(H!B&Hb}cZpx#>zeo_u8$d2o^5``rkCS4hRDc1-6Sq2jl3}TZ^M7Ch(DtkV3nZ}j=bc#
@6Y|kNX)XxNMyqyMv`?f^hoHYJebGs=5K&D6Ws@psN`;=6kLJB0E@-2$bu)&3GId_Si!3`Jy7PpYC3^y3nN;U=z#A$rAr_=fx_YC
CZVRyVB6hMB6GmL9|ZvYJqnXc9i@R7pfml(T*Z347#vpAVGx5BHTspn^yZni=qghTkPJKnM()D_MKM@%lFl_yy?7S<B8H3s>K-@|
1GJuj$}dA1`1;5eee(4LoIX{siNT7KuSGZ~>@77-4ElJVsog}m;~oR0;OG0qG73}Og2AYtxKmj#K_dif_=3^esJw(X&u3^u-0sne
0MRQlkNX3aDl%lV@<zj*{5M`vFgju7Z*GGk8qVUmKj2ghXJQLWuOEm<HnVze!pQRLImvMS9K2e-Z3@Td?-oSG-_OnO=gyDk!ba>;
xV3Lkc4VFD&qHnR`xxx@u4B0Uhtr~CY_LA+u+935pQME8{VJalMwQRM|NS5BaHS{#F#!M
'''

if __name__ == '__main__': main()
