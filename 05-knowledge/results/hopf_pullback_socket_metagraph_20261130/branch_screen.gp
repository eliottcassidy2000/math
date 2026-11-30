\\ Exact good-reduction obstructions for two-branch-point quadratic covers.
\\ Run gp -fq branch_screen.gp. Local twists leave this geometric test invariant.

seed = x^6-33*x^4-33*x^2+1;
old = subst(seed,x,x^2);
ell = ellinit([-36,0]);
testpr = [5,13,17,29,37,41,53,61,73,89,97];
scores = Map();

local_bound(f,p) = {
  my(r=Mod(1,p)*f);
  if(poldegree(r)!=poldegree(f) || poldegree(gcd(r,r'))>0, return(100));
  r /= pollead(r);
  my(key=[p,lift(r)],n);
  if(mapisdefined(scores,key,&n),return(n));
  my(l=hyperellcharpoly(r), a=ellap(ell,p));
  my(ratio=polresultant(y^2-a*y+p,subst(l,x,x*y),y));
  my(fac=factor(ratio),count=0);
  for(i=1,matsize(fac)[1],
    if(poliscyclo(fac[i,1]),count+=poldegree(fac[i,1])*fac[i,2]));
  n=count/2;
  mapput(scores,key,n);
  n;
};

audit(base,bound) = {
  my(total=0, survivors=List(), exclusions=vector(#testpr));
  for(a=0,bound,for(b=if(a==0,1,0),bound,for(c=if(a==0,0,-bound),bound,
    if(gcd([a,b,c])!=1,next);
    my(q=a*x^2+b*x+c);
    if(!poldisc(q),next);
    my(f=q*base/gcd(q,base)^2, killed=0);
    total++;
    for(i=1,#testpr,
      if(local_bound(f,testpr[i])==0,
        exclusions[i]++;
        killed=1;break));
    if(!killed,listput(survivors,[q,vecmin(vector(#testpr,i,local_bound(f,testpr[i])))]));
  )));
  print([total,exclusions,Vec(survivors)]);
  [total,exclusions,Vec(survivors)];
};

require(ok,description) = if(!ok,error(description));

\\ Character quotients and the elliptic isogeny.
cubic=x^3-33*x^2-33*x+1;
require(subst(cubic,x,x^2)==seed,"first quotient");
require(x^6*subst(cubic,x,1/x^2)==seed,"second quotient");
require(subst(cubic,x,x-1)==x*(x^2-36*x+36),"2-torsion");
require(subst(x*(x+24)*(x+48),x,x-24)==x^3-24^2*x,"2-isogenous target");
s=x+1/x;
require(seed/x^3==s*(s^2-36),"reciprocal quotient");
require((x-1/x)^2==s^2-4,"opposite quotient");
G=x*(x^2-4)*(x^2-36);
require(hyperellcharpoly(Mod(1,5)*G)==(x^2-5)^2,"geometric multiplicity control");
require(ellap(ell,5)==-2,"ordinary target");
quart=(x-1)*cubic;
require(x^4*subst(quart,x,1+1/x)==subst(x^3-9*x/2,x,-4*x-2),"shifted quotient");
require(ellap(ellinit([-9/2,0]),5)==-4,"quartic twist trace");

pre=audit(seed,20);
require(pre[1]==14502 && pre[3]==[[x,1],[x^2-1,1]],"predecessor census");
grown=audit(old,20);
require(grown[1]==14502 && grown[3]==[],"rank-three census");

require(mfdim(mfinit([11,2],1))==1,"level eleven genus");
require(mfdim(mfinit([88,2],1))==9,"level eighty-eight genus");
newspace=mfinit([59,2],0);
hecke=charpoly(mfheckemat(newspace,2));
require(mfdim(newspace)==5 && polisirreducible(hecke),"single rational newform orbit");
require(hecke==x^5-9*x^3+2*x^2+16*x-8,"Hecke polynomial");
print("Quotient identities and levels 11, 59, 88 verified.");

positive_counts(p) = {
  my(killed=0, splitkilled=0);
  for(b=0,p-1,for(c=0,p-1,
    my(q=x^2+b*x+c);
    if(local_bound(old*q,p)==0,
      killed++;
      if(kronecker(b^2-4*c,p)==1,splitkilled+=2));
  ));
  [p^2+p+1-killed,p^2+p+1,(p+1)^2-splitkilled,(p+1)^2];
};

{
  my(allbound=1,splitbound=1);
  forprime(p=5,29,
    my(v=positive_counts(p));print([p,v]);
    allbound*=v[1]/v[2];splitbound*=v[3]/v[4]);
  print("Density bounds ",allbound," and ",splitbound);
}
