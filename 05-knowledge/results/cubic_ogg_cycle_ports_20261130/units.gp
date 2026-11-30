\\ Run gp -s 192M -fq units.gp.
require(ok,msg)=if(!ok,error(msg));
D=x^12-33*x^8-33*x^4+1;
model(kind,v)={
  my(a=-1189/288,b=-1121/384,l0=1121/96,l1=1189/144,n,q=3*x^2+2);
  if(kind==1,n=x^3+6*x+v*(x^2-2)*(a+b*x),
    n=x^3+6*x-v*(l0*x-2*l1);q+=v*(l1*x-l0));
  [n-q,q]
};
form(n,q)=n^12-33*n^8*q^4-33*n^4*q^8+q^12;
{
  my(p=53,vs=Set(vector(52,j,j^4%p)),old=hyperellcharpoly(Mod(1,p)*D),target=x^2-14*x+p);
  require(#vs==13 && valuation(old,target)==3,"base multiplicity");
  for(kind=1,2,for(j=1,#vs,
    my(m=model(kind,Mod(vs[j],p)),f=form(m[1],m[2]));
    require(poldegree(gcd(m[1],m[2]))==0 && poldegree(f)>=35 && poldegree(gcd(f,deriv(f)))==0,"smooth genus 17");
    my(cp=hyperellcharpoly(f));require(cp%old==0 && valuation(cp/old,target)==0,"complement at 53")
  );print("Cubic family ",kind,": all 13 nonzero fourth powers at 53 give zero excess."));
  my(m=model(1,Mod(1,5)),f=form(m[1],m[2]),g=gcd(f,deriv(f)),old5=hyperellcharpoly(Mod(1,5)*D));
  require(poldegree(gcd(m[1],m[2]))==0 && poldegree(f)==36 && poldegree(g)==2 && polisirreducible(g),"ordinary conjugate double roots");
  my(c=hyperellcharpoly(f/g^2));require(c%old5==0 && valuation(c/old5,x^2+2*x+5)==0,"normalized main at 5");
  print("First family at 5-adic units: two ordinary double roots, zero excess on normalization.");
}
