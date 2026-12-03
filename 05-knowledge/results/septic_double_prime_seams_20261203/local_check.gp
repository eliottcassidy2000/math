\\ gp -fq local_check.gp
default(parisize,80000000);
ck(a,s)=if(!a,error(s));
h(a,b)=a^3-8*a^2*b+5*a*b^2+b^3;
tate(t)={my(c=t*(t-1),b=t*c);ellinit([1-c,-b,-b,0,0])}
translation(q)={my(s=kronecker(q,5)); if((q-s)%7,return(0)); (Mod([1,1;1,0],q)^((q-s)/7))[1,2]!=0}
badplaces(a,b)={my(out=List(),qs=factor(abs(h(a,b)))[,1]); if((a-5*b)%7==0,listput(out,7)); for(i=1,#qs,my(q=qs[i]); if(q>7 && translation(q),listput(out,q))); Vec(out)}
E=tate(x); Q=ellinit(ellisogeny(E,[0,0],1)); ck(E.disc==x^7*(x-1)^7*h(x,1) && Q.disc==x*(x-1)*h(x,1)^7,"both normalized discriminants");
ck(h(5+7*x,1)==49*(-1+7*x^2+7*x^3),"additive residue");
F=x^7-7*x^5+14*x^3-7*x-3; ck(valuation(subst(F,x,3),7)==1 && lift(Mod(1,7)*subst(F,x,x+3))==x^7,"Eisenstein at seven");
ck(badplaces(2,1)==[13] && badplaces(5,1)==[7] && badplaces(6,5)==[] && badplaces(11,1)==[],"global local tests");
ck(isprime(419) && h(11,1)==419 && 419*kronecker(419,5)%7==6,"only cubic divisor at eleven");
E=tate(11); A=ellminimalmodel(elltwist(E,5)); B=ellminimalmodel(elltwist(ellinit(ellisogeny(E,[0,0],1)),5));
ck(A[1..5]==[1,-1,0,-24172042,45716064116] && B[1..5]==[1,-1,0,-2342545792,-43638859389634],"twisted models");
f=polredabs(4*x^3+A.b2*x^2+2*A.b4*x+A.b6); nf=bnfinit(f,1);
ck(f==x^3-37*x-26 && nf.disc==184360 && nf.no==1 && bnfcertify(nf)==1,"certified 2-division arithmetic");
ck(ellrank(A)[1..2]==[0,0] && ellcard(ellinit(A,3))==1 && ellcard(ellinit(A,13))==14,"rational point group is zero");
ck(ellglobalred(A)[1]==230450 && ellglobalred(B)[1]==230450,"conductor");
forprime(q=2,421,if(q>7,ck(translation(q)==polisirreducible(Mod(1,q)*F),"Frobenius sieve against factorization")));
print("t=2,5,6/5,11: ",apply(z->badplaces(z[1],z[2]),[[2,1],[5,1],[6,5],[11,1]]),"; t=11 rational point group trivial.");
