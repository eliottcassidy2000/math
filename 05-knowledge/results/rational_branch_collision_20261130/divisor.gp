\\ Complete nonsplit complement to the split census in sieve.gp.
\\ Run gp -s 128M -fq divisor.gp
D=x^12-33*x^8-33*x^4+1;
E=ellinit([-36,0]);
require(ok,msg)=if(!ok,error(msg));
quadkey(b,c,p)=lift(b)*p+lift(c);
images(b,c,p)={
  my(u=1-b+c,s=2*(1-c)/u,t=(1+b+c)/u);
  Set([quadkey(b,c,p),quadkey(-b,c,p),quadkey(b/c,1/c,p),quadkey(-b/c,1/c,p),
       quadkey(s,t,p),quadkey(-s,t,p),quadkey(s/t,1/t,p),quadkey(-s/t,1/t,p)])
};
pass(L,a,p)=(L%(x^2-a*x+p)==0 || L%(x^2+a*x+p)==0);
check(p)={
  my(f=Mod(1,p)*D,e=(p-1)/2,base=f^e,a=ellap(E,p),eye=matid(6));
  my(seen=Map(),bad=0,badpass=0,full=0,passing=0,passed=List());
  for(b=0,p-1,for(c=1,p-1,
    if(kronecker(b^2-4*c,p)!=-1 || mapisdefined(seen,b*p+c),next);
    my(o=images(Mod(b,p),Mod(c,p),p));
    for(j=1,#o,mapput(seen,o[j],1));
    my(q=Mod(1,p)*(x^2+b*x+c));
    if(poldegree(gcd(f,q))>0,
      require(f%q==0,"partial nonsplit overlap");
      bad+=#o; if(pass(hyperellcharpoly(f/q),a,p),badpass+=#o); next
    );
    my(power=base*q^e,H=matrix(6,6,i,j,polcoef(power,p*i-j)));
    if(matdet(H-a*eye) && matdet(H+a*eye),next);
    full+=#o;
    if(pass(hyperellcharpoly(f*q),a,p),passing+=#o;listput(passed,[b,c,#o]))
  ));
  require(#seen==p*(p-1)/2 && bad==6,"projective nonsplit coverage");
  print([p,#seen,bad,badpass,full,passing,Vec(passed)]);
  [badpass,passing]
};
\\ Independent small-prime controls, with neither symmetry nor Hasse-Witt pruning.
direct(p)={
  my(f=Mod(1,p)*D,a=ellap(E,p),n=0);
  for(b=0,p-1,for(c=1,p-1,
    if(kronecker(b*b-4*c,p)!=-1,next);
    my(q=Mod(1,p)*(x^2+b*x+c));
    my(res=if(f%q==0,f/q,f*q));
    if(pass(hyperellcharpoly(res),a,p),n++)
  ));n
};
require(direct(5)==4 && direct(11)==0,"uncompressed nonsplit controls");
forced_split=[5,11,29,43,53,107,109,131,149,173,179];
out=vector(#forced_split,i,check(forced_split[i]));
require(out==[[0,4],[0,0],[0,0],[0,0],[0,0],[0,0],[0,12],[0,0],[0,4],[0,0],[0,0]],"local possibilities");
N=prod(i=1,#out,if(out[i]==[0,0],forced_split[i],1));
require(N==315565281217439 && sqrtint((N-1)\5)==7944372,"divisor bound");
{
  my(p=5,q=Mod(1,5)*((x-1)^2-2*2^2),L=hyperellcharpoly(D*q));
  require(L%(x^2+2*x+5)==0,"chosen smooth positive class");
}

\\ A Q(sqrt(2)) branch pair which always has rational parameter on the base.
geocache=Map();
geo(h,k,p)={
  my(f=Mod(1,p)*D*((x-h)^2-2*k^2));
  if(poldegree(gcd(f,f'))>0,return(1));
  my(key=[p,lift(f)],found);
  if(mapisdefined(geocache,key,&found),return(found));
  my(L=hyperellcharpoly(f),a=ellap(E,p));
  my(R=factor(polresultant(y^2-a*y+p,subst(L,x,x*y),y)));
  found=0;for(i=1,matsize(R)[1],if(poliscyclo(R[i,1]),found=1;break));
  mapput(geocache,key,found);found
};
conjugate()={
  my(period=vecprod(forced_split)/5,pr=[7,13,17,19,23,31,37,41,47,59,61,67,71,73],hist=vector(#pr),left=List());
  my(k0=lift(Mod(2,5)/period));
  for(i=-25,25,for(j=-25,25,
    my(h=1+5*i,k=period*(k0+5*j),done=0);
    require(h%5==1 && k%5==2 && k%period==0,"prescribed local factors");
    for(t=1,#pr,if(!geo(h,k,pr[t]),hist[t]++;done=1;break));
    if(!done,listput(left,[h,k]));
  ));
  require(hist==[0,1481,79,958,63,13,6,1,0,0,0,0,0,0] && !#left,"conjugate census");
  print("conjugate pairs: ",[51^2,hist,Vec(left)]);
};
conjugate();
