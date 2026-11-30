\\ Run gp -s 128M -fq tails.gp. Homogeneous numerator/denominator model.
D=x^12-33*x^8-33*x^4+1; E=ellinit([-36,0]);
seedform(n,d)=n^12-33*n^8*d^4-33*n^4*d^8+d^12;
require(ok,msg)=if(!ok,error(msg));
tracecache=Map();
local_gain(f,p)={
  my(red=Mod(1,p)*f,key=[p,lift(red)],score);
  if(mapisdefined(tracecache,key,&score),return(score));
  if(poldegree(red)!=36 || poldegree(gcd(red,red'))>0,return(-1));
  my(L=hyperellcharpoly(red),old=hyperellcharpoly(Mod(1,p)*D),q=divrem(L,old));
  require(q[2]==0 && poldegree(q[1])==24,"inherited polynomial");
  score=valuation(q[1],x^2-ellap(E,p)*x+p);
  mapput(tracecache,key,score);score
};
targetmats=[[1,0,0,1],[1,0,-1,1],[2,-1,0,1],[3,2,1,2]];
checks=[7,11,13];
tailtests(depth)={
  my(tally=matrix(#targetmats,#checks),left=List(),controls=List());
  for(model=1,#targetmats,
    my(m=targetmats[model]);
    for(a=1,8,for(b=1,8,
      my(q=x*(x-1), n=x*q+depth^2*(a^2*(x-1)+b^2*x));
      my(f=seedform(m[1]*n+m[2]*q,m[3]*n+m[4]*q),finished=0,okpr=List());
      for(i=1,#checks,
        my(k=local_gain(f,checks[i]));
        if(k==0,tally[model,i]++;finished=1;break);
        if(k>0,listput(okpr,[checks[i],k]))
      );
      if(#okpr>=2,listput(controls,[model,a,b,Vec(okpr)]));
      if(!finished,listput(left,[model,a,b]))
    ))
  );
  my(expected=if(depth==53,[35,29,0;33,29,2;33,29,2;0,64,0],[30,34,0;28,30,6;28,30,6;0,64,0]));
  require(tally==expected && !#left,"two-pair census");
  print("Depth parameter ",depth,"; first rejections: ",tally);
  print("Survivors ",Vec(left),"; two good earlier local positives: ",#controls);
  if(#controls,print("first such example ",controls[1]));
};
tailtests(53);
tailtests(265);
{
  my(m=vecprod([5,7,11,13,17,19,23,29,31,41,47,53,59,71]));
  require(m==14300857412628231445 && m%37==1,"Ogg primes and 53");
  my(q=x*(x-1),n=x*q+2*x-1,f=seedform(Mod(1,37)*n,Mod(1,37)*(q-n)));
  my(comp=hyperellcharpoly(f)/hyperellcharpoly(Mod(1,37)*D),fac=x^2-ellap(E,37)*x+37);
  require(type(comp)=="t_POL" && poldegree(comp)==24,"complement");
  require(comp%fac==-6133124288690118720*x-9903994002385719984,"37 witness");
  require(polisirreducible(Mod(1,37)*(n^2+2*n*(q-n)-(q-n)^2)) && polisirreducible(Mod(1,37)*(n^2-2*n*(q-n)-(q-n)^2)), "Galois orbit sextics");
  print("All selected good Ogg primes and 53, but no fourth at 37: ",m);
}
