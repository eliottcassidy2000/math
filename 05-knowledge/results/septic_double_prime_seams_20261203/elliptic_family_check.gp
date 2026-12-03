\\ Fifteen actual elliptic fibers with the golden septic Galois action.
check(b,s)=if(!b,error(s));
phi=Mod(z,z^2-z-1); u=phi+1;
records=[[4, 176/5, 3968/25, 5, 32/5*phi - 36/5],\
[4/3, 176/405, 512/18225, 6, 32/45*phi - 4/5],\
[6, -5/4, 125/2, 4, 1/2*phi + 1],\
[6/5, -1/5, 19/125, 1, 1/5*phi + 2/5],\
[7/4, 33251/19220, 11988293/23832800, 1, 373/310*phi - 137/155],\
[9, -37341/605, 26324919/33275, 2, 171/55*phi - 558/55],\
[10, -279/5, 24057/25, 5, 33/5*phi - 69/5],\
[15/13, 40025/257049, 1957625/130323843, 2, 185/507*phi - 40/507],\
[17/5, 556/625, 229504/15625, 5, 22/25*phi - 4/25],\
[17/12, -2699/20736, 1137673/2985984, 1, 49/144*phi + 17/48],\
[24, -2071/5, 2145901/25, 3, 86/5*phi - 183/5],\
[28/25, 9931/390625, 13894301/244140625, 6, 116/625*phi + 1/25],\
[29/20, 1429/2500, 11771/100000, 3, 17/25*phi - 21/50],\
[48/7, -39691/12005, 125527081/2941225, 4, -71/245*phi + 488/245],\
[64/49, 781/2205, 545563/11344725, 6, 62/105*phi - 61/105]];
xs=List(); narrow=List();
miller(t,Q)={my(c=t*(t-1),b=t*c,X=Q[1],Y=Q[2]);(Y*(Y-c*X)/((X-b)*(X-c)))^2*(Y-(t-1)*X)}
{for(i=1,#records,my(t=records[i][1],X=records[i][2],Y=records[i][3],k=records[i][4],l=records[i][5],c=t*(t-1),b=t*c,E=ellinit([1-c,-b,-b,0,0]),Q=[X,((2*phi-1)*Y-(1-c)*X+b)/2],a=numerator(t),d=denominator(t));check((2*Q[2]+(1-c)*X-b)^2==4*X^3+E.b2*X^2+2*E.b4*X+E.b6,"curve");check(miller(t,Q)==u^k*l^7,"Miller identity");listput(xs,E.j);if(!#select(q->kronecker(q,5)==1,Vec(factor(abs(a*d*(a-d)))[,1])),listput(narrow,t)))}
check(#Set(Vec(xs))==15,"distinct j");check(#narrow==13,"unit line");print("Exact counts: ",#xs," j-invariants, ",#narrow," forced unit lines");
t=24;c=t*(t-1);b=t*c;A=elltwist(ellinit([1-c,-b,-b,0,0]),5);
C=bnfinit(polredabs(4*x^3+A.b2*x^2+2*A.b4*x+A.b6),1);
check(C.disc==5154024 && C.no==1 && bnfcertify(C) && ellrank(A)[1..2]==[2,2],"t=24 rank two");
\\ An explicit degree-seven cover whose cusp divisor has the required degree-21 residue field.
etaCubic=Mod(z,z^3+z^2-2*z-1); r=etaCubic^2+3*etaCubic+2; phix=Mod(x,x^2-x-1);
v=(etaCubic+phix)/(etaCubic+1-phix); w=(1+phix)*v^7; aa=polcoef(lift(w+1/w),0,x);
D7(x)=x^7-7*x^5+14*x^3-7*x;
T(y)=(1676*y+1158945187)/(-10883*y+1342955309);
h(x)=x^3-8*x^2+5*x+1;
check(h(r)==0 && T(aa)==r && poldegree(lift(aa),z)==2,"cubic identity");
f=T(D7(x)); H=Pol(numerator(h(f)));check(poldegree(H)==21 && polisirreducible(H),"21-degree cusp pullback");
for(i=0,12,check(subst(f,x,Mod(i,13))==Mod(7,13),"finite local obstruction"));
check(Mod(1676,13)/Mod(-10883,13)==Mod(7,13),"point at infinity");
print("Rank two at t=24. Irreducible degree-21 cusp polynomial. Degree-seven example fails at 13.");

\\ A second degree-seven cover satisfies the local tests at every integral input.
first=3*etaCubic^2-5*etaCubic-3; second=2*etaCubic^2-etaCubic+4;
beta=first+second*phix; betabar=first+second*(1-phix);
check(abs(norm(first^2+first*second-second^2))==284171,"relative norm");
w=(1+phix)*(beta/betabar)^7; aa=polcoef(lift(w+1/w),0,x);
mob=[7874027363967566690144899787994967117,78332120588838724959738367206453928571234,-55858235196800592926187791726662978714,9955717059200624598485761001289470124157];
num(y)=mob[1]*y+mob[2];
den(y)=mob[3]*y+mob[4];
cusp(a,b)=a^3-8*a^2*b+5*a*b^2+b^3;
translation(q)={if(q<=7,return(0));my(e=kronecker(q,5));if((q-e)%7,return(0));(Mod([1,1;1,0],q)^((q-e)/7))[1,2]!=0};
detM=abs(mob[1]*mob[4]-mob[2]*mob[3]);
check(gcd(mob)==1 && detM>0 && num(aa)/den(aa)==r,"interpolating matrix");
badFactors=Vec(factor(284171*detM)[,1]);
check(prod(i=1,#badFactors,isprime(badFactors[i])),"prove exceptional factors prime");
check(select(q->translation(q),badFactors)==[13,29,239],"all exceptional translations");
for(i=1,3,my(q=[13,29,239][i]);for(s=0,q-1,check(cusp(num(D7(s)),den(D7(s)))%q,"finite projective residue")));
check(vector(3,i,cusp(mob[1],mob[3])%[13,29,239][i])==[12,0,0],"source at infinity");
check(gcd(mob[1],mob[3])%29 && gcd(mob[1],mob[3])%239,"finite denominators rejected");
check(valuation(detM,7)==2 && (mob[1]-5*mob[3])%7,"seven, including infinity");
for(s=0,342,my(a=num(D7(s)),b=den(D7(s)),g=gcd(a,b));check((a/g-5*b/g)%7,"normalized seven-adic residue"));
for(i=1,3,my(f=[num(D7(x)),den(D7(x)),num(D7(x))-den(D7(x))][i]);check(polisirreducible(f),"rational cusps excluded"));
check(polisirreducible(cusp(num(D7(x)),den(D7(x)))),"second irreducible cusp pullback");
print("Every integer input passes every local test. For a rational input c/d the exact condition is gcd(d,29*239)=1.");
