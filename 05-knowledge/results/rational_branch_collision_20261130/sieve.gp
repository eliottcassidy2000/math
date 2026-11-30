\\ Run gp -fq -s 128M sieve.gp.
D=x^12-33*x^8-33*x^4+1;
E=ellinit([-36,0]);
require(ok,msg)=if(!ok,error(msg));

\\ Projective point p represents infinity. The eight substitutions preserve
\\ the seed branch locus and change D only by a square and a constant.
negpt(u,p)=if(u==p,p,(-u)%p);
invpt(u,p)=if(u==p,0,if(u==0,p,lift(1/Mod(u,p))));
cayley(u,p)=if(u==p,1,if(u==p-1,p,lift(Mod(u-1,p)/(u+1))));
images(u,p)={
  my(v=cayley(u,p),a=invpt(u,p),b=invpt(v,p));
  [u,negpt(u,p),a,negpt(a,p),v,negpt(v,p),b,negpt(b,p)]
};
key(u,v,p)=min(u,v)*(p+1)+max(u,v);
orbit(u,v,p)={
  my(left=images(u,p),right=images(v,p));
  Set(vector(8,i,key(left[i],right[i],p)))
};
branch(u,v,p)=Mod(1,p)*(x-u)*if(v==p,1,x-v);
passes_rational(L,p,a)=(L%(x^2-a*x+p)==0 || L%(x^2+a*x+p)==0);
require(subst(D,x,-x)==D && x^12*subst(D,x,1/x)==D,"seed signs");
require((1+x)^12*subst(D,x,(x-1)/(x+1))==-64*D,"seed Cayley");

\\ Hasse-Witt screening on all separated projective pairs, followed by
\\ full characteristic polynomials on every undecided orbit. For inert
\\ primes eigenvalue 0 is necessary because an ordinary sixfold cannot
\\ contain a supersingular elliptic factor.
forced(p)={
  my(a=ellap(E,p),seed=Mod(1,p)*D,e=(p-1)/2,power=seed^e);
  my(seen=Map(),count=0,full=0,passing=0,unit=matid(6));
  require(poldegree(gcd(seed,seed'))==0,"bad seed reduction");
  for(i=0,p-1,require(subst(seed,x,i)!=0,"rational seed root"));
  for(i=0,p-1,for(j=i+1,p,
    if(mapisdefined(seen,key(i,j,p)),next);
    my(o=orbit(i,j,p),q=branch(i,j,p));
    for(k=1,#o,mapput(seen,o[k],1));
    count++;
    my(coefs=power*q^e,h=matrix(6,6,r,c,polcoef(coefs,p*r-c)));
    if(matdet(h-a*unit) && matdet(h+a*unit),next);
    full++;
    if(passes_rational(hyperellcharpoly(seed*q),p,a),passing+=#o)
  ));
  require(#seen==p*(p+1)/2,"incomplete pair census");
  print([p,#seen,count,full,passing]);
  passing==0
};

\\ Verify small cases independently on every pair, including infinity,
\\ without orbit reduction or the characteristic-p shortcut.
plain(p)={
  my(a=ellap(E,p),n=0);
  for(i=0,p-1,for(j=i+1,p,
    if(passes_rational(hyperellcharpoly(D*branch(i,j,p)),p,a),n++)));
  n
};
forcedpr=[5,11,29,43,53,107,109,131,149,173,179];
for(i=1,#forcedpr,require(forced(forcedpr[i]),"nonempty residual"));
require(plain(11)==0 && plain(13)==27 && plain(29)==0,"independent census");
M=vecprod(forcedpr);
require(M==25625478661262133995 && sqrtint((M-1)\2)==3579488696,"height bound");
p=13; L=hyperellcharpoly(D*branch(0,4,p));require(L%(x^2+6*x+13)==0,"positive control at 13");
p=19; L=hyperellcharpoly(D*branch(2,7,p));require(L%(x^2+19)==0,"positive control at 19");

\\ Geometric screen on branches deliberately passing all eleven collisions
\\ and actual local elliptic divisibility at two further smooth primes.
cache=Map();
geometric(r,s,p)={
  r=r%p; s=s%p; if(r==s,return(1));
  my(k=orbit(r,s,p)[1],n);
  if(mapisdefined(cache,[p,k],&n),return(n));
  my(i=k\(p+1),j=k%(p+1),q=branch(i,j,p),f=D*q);
  if(poldegree(gcd(f,f'))>0,return(1));
  my(L=hyperellcharpoly(f),a=ellap(E,p));
  my(R=factor(polresultant(y^2-a*y+p,subst(L,x,x*y),y)));
  n=0;for(h=1,matsize(R)[1],if(poliscyclo(R[h,1]),n=1;break));
  mapput(cache,[p,k],n);n
};
targetpr=[37,23,31,41,47,59,61];
target(B)={
  my(hist=vector(#targetpr),left=List());
  for(i=-B,B,for(j=-B,B,
    my(r=78+247*i,s=r+(49+247*j)*M,done=0);
    require((s-r)%M==0 && r%13==0 && s%13==4 && r%19==2 && s%19==7,"target residues");
    for(k=1,#targetpr,if(!geometric(r,s,targetpr[k]),hist[k]++;done=1;break));
    if(!done,listput(left,[i,j]))
  ));
  print([(2*B+1)^2,hist,Vec(left)]);
  require(#left==0 && hist==[9096,736,285,36,39,8,1],"geometric census");
};
target(50);
{
  for(i=1,2,my(p=[5,53][i],a=ellap(E,p));
    require(hyperellcharpoly(Mod(1,p)*D)==(x^2-a*x+p)^3*(x^2-p)^2,"collision normalization"));
  for(i=0,18,my(j=(i+M)%19);
    require(!passes_rational(hyperellcharpoly(D*branch(min(i,j),max(i,j),19)),19,0),"shortest integer gap"));
  require(prod(i=1,#forcedpr,forcedpr[i]+1)==37809729624268800000,"density denominator");
  print("Validated nodal signs, integer gap, and density bound.")
}
