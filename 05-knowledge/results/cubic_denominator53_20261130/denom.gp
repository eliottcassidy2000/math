\\ Denominator cusp of the split cubic. Run gp -s 192M -fq denom.gp .
require(ok,msg)=if(!ok,error(msg));
D=x^12-33*x^8-33*x^4+1; A=1121/96; B=1189/144;
{
  my(e=y,v=z,u=x,n=u^3+6*u-(A*u-2*B)/e^2,q=3*u^2+2+(B*u-A)/e^2);
  require(n*e^2/u==(e*u)^2+6*e^2-A+2*B/u,"node numerator");
  require(q*e^2/u==3*e*(e*u)+2*e^2/u+B-A/u,"node denominator");
}
p=53; a=Mod(A,p); b=Mod(B,p); r=-1-a/b;
require(lift(a)==31 && lift(b)==2 && lift(a^2-2*b^2)==52 && lift(r)==10,"central charts");
require(lift(subst(D,x,r))==51 && kronecker(51,p)==-1,"nonsplit pair of nodes");
M=hyperellcharpoly(Mod(1,p)*D);F=subst(D,x,r+x^2/b);
require(poldegree(F)==24 && poldegree(gcd(F,deriv(F)))==0,"smooth genus eleven");
T=hyperellcharpoly(F); target=x^2-14*x+53;
require(T%M==0 && valuation(M,target)==3 && valuation(T/M,target)==0,"old factors exhaust T");
print("r,D(r) = ",[lift(r),lift(subst(D,x,r))],"; genera 5 and 11; E multiplicities ",[valuation(M,target),valuation(T,target)]);
print("Degree-12 Frobenius complement = ",T/M);
j=ffgen(ffinit(p,2),'s);t0=10+0*j;w=sqrt(subst(D,x,t0));E=ellinit([-36+0*j,0]);
toE(v,w0)={my(h=v+1);[(w0^2/h^2+24)/4,w0*(36-h^2)/(8*h^2)]};
g1=toE(t0^4,w);g2=toE(t0^(-4),w/t0^6);g3=[t0^2+t0^-2,w/t0^3];
delta=elladd(E,g2,ellmul(E,g3,2));
require(ellmul(E,delta,2)==[0] && ellorder(E,g3)==34 && ellorder(E,g2)==34,"node gluing");
print("Node orders ",[ellorder(E,g1),ellorder(E,g2),ellorder(E,g3)],"; g2(P)+2g3(P) = ",delta);
{
  my(d=sqrt(2+0*j),c=2952*d-4176,h(s)=-1+(s^2-a)/b);
  require(h(6/c)==d-1 && h(-6/c)==d-1 && 6/c!=-6/c,"marked quadratic component");
  my(deg=12+2*4,k=[0,8,-4],G=[24,24,12]);
  require(deg-sum(i=1,3,k[i]^2/G[i])==16,"level 88 residual");
  print("Degree and Gram residual = ",[deg,16]);
}
