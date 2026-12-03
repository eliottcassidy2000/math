\\ Exact rational point, descent function, isogeny and local obstruction.
\\ Run gp -fq elliptic_check.gp from this directory.
default(parisize,50000000);
check(test,label)=if(!test,error(label));
phi=Mod(z,z^2-z-1);
u=phi+1;
t=6/5; c=t*(t-1); b=t*c;
Et=ellinit([1-c,-b,-b,0,0]);
point=[-1/5,(19*phi+18)/125];
check(ellisoncurve(Et,point),"Tate point");
check((2*point[2]+Et.a1*point[1]+Et.a3)/(2*phi-1)==19/125,"rational twist ordinate");
miller(t,Q)={my(c=t*(t-1),b=t*c,X=Q[1],Y=Q[2]); (Y*(Y-c*X)/((X-b)*(X-c)))^2*(Y-(t-1)*X)}
check(miller(t,point)==((phi+2)/5)^7*u,"golden Kummer class");
\\ An integral model of the same curve gives smaller coefficients in the dual isogeny.
E=ellinit([-29,150,150,0,0]);
scaled=ellinit([19,-180,-4500,0,0]);
ch=[1,-150,24,-4500];
check(ellchangecurve(E,ch)[1..5]==scaled[1..5],"integral model");
newPoint=ellchangepointinv([625*point[1],15625*point[2]],ch);
check(newPoint==[-275,2375*phi-5250],"integral marked point");
check(ellorder(E,[0,0])==7 && elltors(E)[1]==7,"original torsion");
tw=elltwist(E,5);
check(elltors(tw)[1]==1 && ellcard(ellinit(tw,11))==14 && ellcard(ellinit(tw,37))==41,"twisted torsion");
divisionCubic=polredabs(4*x^3+tw.b2*x^2+2*tw.b4*x+tw.b6);
divisionField=bnfinit(divisionCubic,1);
check(divisionField.disc==-41880 && divisionField.no==1 && bnfcertify(divisionField),"2-division arithmetic");
rankBounds=ellrank(tw)[1..2];
check(rankBounds==[1,1],"rank bounds");
\\ Locate the dual degree-seven map. Its x-coordinate is dual[1]/dual[3]^2.
iso=ellisomat(E,7);
check(iso[2]==[1,7;7,1],"seven-isogeny class");
dual=iso[1][2][3]; shortModel=iso[1][2][1];
fiberRoot(n,poly)={my(Q=ellmul(E,newPoint,n),X=simplify(lift(Q[1])),eq=dual[1]-X*dual[3]^2,K=nfinit(poly),r=nfroots(K,eq)); check(poldegree(eq)==7 && polisirreducible(eq) && #r==1,"septic division fiber"); r[1]}
F=z^7-7*z^5+14*z^3-7*z-3; G=F-4;
w1=fiberRoot(1,F); w2=fiberRoot(2,G); alpha=Mod(z,F);
check(subst(G,z,alpha^2-2)==0,"paired Dickson root");
ellDouble=(w1^4-2*shortModel[1]*w1^2-8*shortModel[2]*w1+shortModel[1]^2)/(4*(w1^3+shortModel[1]*w1+shortModel[2]));
check(ellDouble==subst(lift(w2),z,alpha^2-2),"elliptic doubling of the paired sheet");
\\ Symbolic and local tests used in the sieve.
c=x*(x-1); b=x*c; family=ellinit([1-c,-b,-b,0,0]); h=x^3-8*x^2+5*x+1;
check(family.disc==x^7*(x-1)^7*h && polresultant(h,family.c4)==49,"multiplicative places");
s=Mod(z,z^3+z^2-2*z-1);
check(subst(h,x,s^2+3*s+2)==0 && poldisc(h)==2401,"cyclotomic cubic");
check(select(a->subst(h,x,a)%13==0,[0..12])==[2,7,12],"three residue classes");
check(polisirreducible(Mod(1,13)*F),"local septic at 13");
Ebad=ellinit([-1,-4,-4,0,0]); badTw=elltwist(Ebad,5); badQuot=elltwist(ellinit(ellisogeny(Ebad,[0,0],1)),5);
check(ellap(badTw,13)==1 && ellap(badQuot,13)==1 && elllocalred(badTw,13)[4]==1 && elllocalred(badQuot,13)[4]==7,"split Tate components");
print("Miller class u, two irreducible fibers, exact doubled address, rank ",rankBounds,", obstruction at 13.");
