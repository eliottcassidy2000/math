\\ Run gp -s 256M -fq search.gp .
D=x^12-33*x^8-33*x^4+1; E=ellinit([-36,0]);
aa=-1189/288; bb=-1121/384;
check(ok,msg)=if(!ok,error(msg));
d=Mod(y,y^2-2); C=subst(deriv(D),x,d-1)/8;
check(C==2952*d-4176 && 2*d*(aa+bb*d)*C^2==-36,"tail target over Q(sqrt(2))");
Q=3*x^2+2; N=x^3+6*x;
check(N-d*Q==(x-d)^3,"central cubic ramification");
W0=N+y*(x^2-2)*(aa+bb*x);
crit=deriv(W0,x)*Q-W0*deriv(Q,x);
check(poldisc(crit,x)==-y^2*(1121*y-384)*(16904333611*y+384)*(15079691*y^2+5165568*y+1769472)/4076863488,"simple critical points");
check(polresultant(W0,Q,x)==(15079691*y^2+5165568*y+1769472)/3456,"degree three");
T0=N-Q; central=(T0^12-33*T0^8*Q^4-33*T0^4*Q^8+Q^12)/(x^2-2)^2;
main53=hyperellcharpoly(Mod(1,53)*central)/hyperellcharpoly(Mod(1,53)*D);
check(type(main53)=="t_POL" && valuation(main53,x^2-14*x+53)==0,"exact central main multiplicity");
check(ellap(E,5)==-2 && ellap(ellinit([-144,0]),5)==2,"distinguish quadratic twist");
print("Stable Jacobian: three rational E copies on main, exactly one on conjugate tail pair.");
cache=Map();
new_local(z,p)={
  my(key=[(z%p)^4%p,p],n);
  if(mapisdefined(cache,key,&n),return(n));
  my(v=Mod(z,p)^4,T=N+v*(x^2-2)*(aa+bb*x)-Q);
  my(f=T^12-33*T^8*Q^4-33*T^4*Q^8+Q^12);
  if(poldegree(f)<35 || poldegree(gcd(f,f'))>0,n=-1,
    my(cp=hyperellcharpoly(f),old=hyperellcharpoly(Mod(1,p)*D));
    check(cp%old==0,"old factor");
    n=valuation(cp/old,x^2-ellap(E,p)*x+p);
  );mapput(cache,key,n);n
};
pp=[7,11,13,17,19,23,29,31,37];
audit(mult,count,expected)={
  my(hist=vector(#pp));
  for(n=1,count,
    my(k=1);while(k<=#pp && new_local(mult*n,pp[k])!=0,k++);
    check(k<=#pp,"unexcluded candidate");hist[k]++;
  );check(hist==expected,"wrong tally");print([mult,count,hist])
};
audit(265,512,[293,160,54,2,2,1,0,0,0]);
audit(265*7*11*13*17*19,64,[0,0,0,0,0,51,10,2,1]);
