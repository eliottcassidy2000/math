\\ Run gp -s 128M -fq octahedral.gp.
D=x^12-33*x^8-33*x^4+1;
ell=ellinit([-36,0]);
require(ok,why)=if(!ok,error(why));
F=x^8+14*x^4+1;
H=x*(x^4-1);
num=(x+16)^3;
den=108*x^2;
j=num/den;
other=4*(x+1)^3/(27*x);
v=x^2+x^(-2);
z=v^2-4;
require(F^3-D^2==108*H^4,"octahedral relation");
require(subst(j,x,z)==F^3/(108*H^4),"cubic under the seed");
require(j-1==(x-32)^2*(x+4)/den,"ramified 1 fiber");
require(subst(j,x,16/x)==other,"dual cubic");
require(poldisc(subst(num,x,y)-x*subst(den,x,y),y)==2^20*3^9*x^2*(x-1),"discriminant");
require(subst(3*(j-1),x,z)==(D/(6*H^2))^2,"signed parameter");
require(subst(j,x,x^2-4)==subst(subst(j,x,x^2-4),x,2*(x+6)/(x-2)),"normal deck generator");
chebcoord=2*(x-8)/(x+16);
require(j==4/(2-chebcoord^3+3*chebcoord),"Chebyshev source normal form");
aj=x^2; bj=x;
jinv(a,b)=256*(a^2-3*b)^3/(b^2*(a^2-4*b));
zmod=aj^2/bj-4;
require(jinv(aj,bj)==1728*subst(other,x,zmod),"source j-invariant");
require(jinv(-2*aj,aj^2-4*bj)==1728*subst(j,x,zmod),"quotient j-invariant");
model(n,d)=n^12-33*n^8*d^4-33*n^4*d^8+d^12;
curves=[[num,den],[53*num,den],[53*den,num],[53*den,num-den]];
remainderlist=List();
{
  my(p=5,base=hyperellcharpoly(Mod(1,p)*D),e=x^2-ellap(ell,p)*x+p);
  require(valuation(base,e)==3,"three inherited local factors");
  for(i=1,#curves,
    my(f=model(Mod(1,p)*curves[i][1],Mod(1,p)*curves[i][2]));
    require(poldegree(f)==36 && poldegree(gcd(f,f'))==0,"smooth genus 17");
    my(total=hyperellcharpoly(f),q=divrem(total,base));
    require(q[2]==0 && poldegree(q[1])==24,"old factor and dimension");
    my(r=q[1]%e);require(r!=0,"unexpected elliptic gain");listput(remainderlist,r);
  );
  require(Vec(remainderlist)==[-46702656*x+59920560,-46702656*x+59920560,-46702656*x+59920560,-669404736*x+858861360],"Frobenius remainders");
}
dual1=model(num,den);
dual2=model(4*(x+1)^3,27*x);
require(poldegree(dual1)==36 && poldegree(dual2)==36,"horizontal branch counts");
require(gcd(dual1,dual1')==1 && gcd(dual2,dual2')==1 && gcd(dual1,dual2)==1,"72 distinct branch points");
print("Octahedral and dual modular cubics, S3 normal closure, and 72 branch points verified.");
print("Frobenius remainders at 5: ",Vec(remainderlist));
