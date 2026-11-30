\\ Direct local proof at 53. No symmetry reduction, no Hasse-Witt pruning.
\\ Run gp -s 128M -fq prime53.gp.
D=x^12-33*x^8-33*x^4+1;
E=ellinit([-36,0]);
p=53; seed=Mod(1,p)*D; atrace=ellap(E,p);
require(ok,msg)=if(!ok,error(msg));
positive(L)=(L%(x^2-atrace*x+p)==0 || L%(x^2+atrace*x+p)==0);
counts=[0,0,0]; hits=[0,0,0];
test(q,kind)={
  my(f=if(kind==3,seed/q,seed*q));
  counts[kind]++;
  if(positive(hyperellcharpoly(f)), hits[kind]++);
};
{
  for(b=0,p-1,test(Mod(1,p)*(x+b),1));
  for(b=0,p-1,for(c=0,p-1,
    my(delta=kronecker(b^2-4*c,p),q=Mod(1,p)*(x^2+b*x+c));
    if(delta==0,next);
    if(poldegree(gcd(q,seed))>0,require(delta==-1 && seed%q==0,"overlap");test(q,3),
      test(q,if(delta==1,1,2)));
  ));
  require(counts==[1431,1372,6] && hits==[0,0,0],"incomplete check at 53");
  require(hyperellcharpoly(seed)==(x^2-14*x+53)^3*(x^2-53)^2,"seed normalization");
  require(hyperellcharpoly(Mod(1,p)*x*(x^2-4)*(x^2-36))==(x^2-53)^2,"supersingular complement");
  require(ellap(E,19)==0 && kronecker(-19,53)==-1,"rational 53-isogeny control");
  print("At 53, split / disjoint conjugate / overlapping counts: ",counts," hits ",hits);
  print("Normalization, ordinary/supersingular separation, and irreducibility at 19 verified.");
}
