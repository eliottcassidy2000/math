\\ Run gp -s 192M -fq star.gp.
ck(ok,msg)=if(!ok,error(msg));
d=Mod(y,y^2-2); D=x^12-33*x^8-33*x^4+1;E=ellinit([-36,0]);
seed(n,q)=n^12-33*n^8*q^4-33*n^4*q^8+q^12;
model(e,b)={
  my(r=[0,1,2],f=prod(j=1,3,x-r[j]-e*b[j]*d),g=prod(j=1,3,x-r[j]+e*b[j]*d));
  my(n=subst(liftall((g+f)/2),y,0),q=subst(liftall((g-f)/(2*d)),y,0));
  ck(n-d*q==f && n+d*q==g,"split triples");[n-q,q]
};
K=ellinit([-36,0],53);P=[25/4,35/8]*Mod(1,53);T=[Mod(0,53),Mod(0,53)];S=[Mod(6,53),Mod(0,53)];
ck(ellmul(K,P,5)==T && elladd(K,S,T)==[-6,0]*Mod(1,53),"three distinct targets on rational leaves");
ck(204-40^2/24-4^2/12==136,"old projection");
localextra(m,p)={
  my(n=Mod(1,p)*m[1],q=Mod(1,p)*m[2],f=seed(n,q));
  if(poldegree(f)<35 || poldegree(gcd(f,deriv(f)))>0,return(-1));
  my(c=hyperellcharpoly(f),old=hyperellcharpoly(Mod(1,p)*D));ck(c%old==0,"old factor");
  valuation(c/old,x^2-ellap(E,p)*x+p)
};
{
 my(e=53,ps=[5,7,11,13,17,19,23,29,31,37],n=0,h=vector(#ps),bad=List(),sing=List());
 for(a=1,4,for(b=1,4,for(c=1,4,
  my(m=model(e,[a,b,c]),A=m[1],Q=m[2],w=deriv(A)*Q-A*deriv(Q));
  ck(poldegree(gcd(A,Q))==0,"genuine cubic");
  if(poldegree(w)<3 || poldegree(gcd(w,deriv(w)))>0,listput(sing,[a,b,c]);next);
  my(j=1);while(j<=#ps && localextra(m,ps[j])!=0,j++);
  if(j<=#ps,h[j]++,listput(bad,[a,b,c]));n++
 )));print("Cubic parameter choices, simple, other, exclusions, survivors = ",[64,n,Vec(sing),h,Vec(bad)]); ck(#bad==0,"remaining candidates");
}
QQ=[12,-36];P0=[25/4,35/8];
ck(ellmul(E,QQ,2)==P0,"rational halving");
for(j=1,2,my(n=[3,5][j],Tn=ellmul(E,P0,n),pp=Vec(factor(numerator(Tn[1]))[,1]));ck(pp==[[5,313,4969],[5,29,53,173,941,2621,1124041]][j],"prime support for node value");for(i=1,#pp,my(p=pp[i]);ck(p%4==1 && ellmul(ellinit([-36,0],p),Mod(1,p)*P0,n)==[0,0]*Mod(1,p),"Gaussian condition"));print(n," times P gives (0,0) at exactly ",pp," among good odd primes."));
{
 my(e=5*29*53,ps=[7,11,13,17,19,23,31,37],hist=vector(#ps),left=List());
 for(a=1,3,for(b=1,3,for(c=1,3,my(m=model(e,[a,b,c]),j=1);while(j<=#ps && localextra(m,ps[j])!=0,j++);if(j<=#ps,hist[j]++,listput(left,[a,b,c])))));
 print("Three-prime gluing: ",hist,", unresolved ",Vec(left));ck(#left==0,"triple-prime check")
}
