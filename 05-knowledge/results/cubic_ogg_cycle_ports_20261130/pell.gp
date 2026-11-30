require(ok,s)=if(!ok,error(s));
P=275807; S=4*P^2+2; T=ellinit([0,S,0,1,0]); N=ellglobalred(T)[1];
require(N==11104879520 && ellrootno(T)==1,"conductor and functional-equation sign");
require(gcd(ellcard(T,11),ellcard(T,13))==4 && ellmul(T,[-1,2*P],2)==[0,0],"torsion");
F=ellinit([0,-2*(P^2-1),0,(P^2+1)^2,0]);
rk=ellrank(F);
require(rk[2]==0,"Cassels descent rank upper bound on isogenous curve");
print("4-isogenous curve rank bounds and Cassels information: ",rk);
d=Mod(t,t^2-2); C=2952*d-4176; A=-4756/1152; B=-3363/1152;
k=C*(A-B*d)/12;
require(k==(1-d)^15/96 && (1-d)^15==P-195025*d,"Pell unit");
q=(x-d)^2+y^4*(x+d)*(A+B*x);
require(poldisc(q,x)==(12*y^2/C)^2*(1+k^2*y^4),"quadratic discriminant");
require((1+k^2*y^4)*(1+(275807+195025*d)^2*y^4/96^2)==1+S*(y^2/96)^2+(y^2/96)^4,"norm polynomial");
atanpartial(v,n)=sum(j=0,n,(-1)^j/((2*j+1)*v^(2*j+1)));
{
  my(K=10^20,piL=314159265358979/10^14,piH=314159265358980/10^14);
  require(piL < 16*atanpartial(5,11)-4*atanpartial(239,4) && piH > 16*atanpartial(5,12)-4*atanpartial(239,3),"Machin pi interval");
  my(w=sqrtint(N*K^2),cL=2*piL*K/(w+1),cH=2*piH*K/w);
  my(rL=floor(K*(1-cH+cH^2/2-cH^3/6)),rH=ceil(K*(1-cL+cL^2/2-cL^3/6+cL^4/24)));
  require(0<rL && rL<=rH && rH/K<1-1/20000,"exponential interval");
  my(M=400000,a=ellan(T,M),l=0,h=0);
  forstep(n=M,1,-1,
    l=floor(K*a[n]/n)+floor(min(rL*l,rH*l)/K);
    h=ceil(K*a[n]/n)+ceil(max(rL*h,rH*h)/K)
  );
  l=2*min(rL*l,rH*l)/K^2; h=2*max(rL*h,rH*h)/K^2;
  require(826/1000<l && h<827/1000,"certified partial sum");
  require(80000/(8/3)^20<1/4000,"tail bound");
  print("N = ",N,", root number +1, torsion size 4; truncated sum in (0.826,0.827), tail < 0.00025");
  print("Exact partial-sum enclosure: ",l," to ",h);
}
