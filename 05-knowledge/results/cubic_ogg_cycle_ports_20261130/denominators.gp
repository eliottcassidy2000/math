\\ Exact probes in both remaining denominator classes. Run in this directory.
require(ok,msg)=if(!ok,error(msg));
D=x^12-33*x^8-33*x^4+1; E=ellinit([-36,0]); cache=Map();
extra(kind,z,p)={
  my(v=Mod(z,p)^4,key=[kind,lift(v),p],r,n,q=3*x^2+2);
  if(mapisdefined(cache,key,&r),return(r));
  if(kind==1,n=x^3+6*x+v*(x^2-2)*(-1189/288-1121*x/384),
    n=x^3+6*x-v*(1121*x/96-1189/72);q+=v*(1189*x/144-1121/96));
  n-=q;my(f=n^12-33*n^8*q^4-33*n^4*q^8+q^12);
  if(poldegree(f)<35 || poldegree(gcd(f,deriv(f)))>0,r=-1,
    my(c=hyperellcharpoly(f),old=hyperellcharpoly(Mod(1,p)*D));
    require(c%old==0,"full seed polynomial");r=valuation(c/old,x^2-ellap(E,p)*x+p));
  mapput(cache,key,r);r
};
test(kind,q)={
  my(ps=[7,11,13,17,19,23,29,31,37,41,43,47,59,61],hist=vector(#ps),left=List(),cnt=0);
  for(a=1,128,if(gcd(a,5*q)!=1,next);cnt++;
    my(j=1);while(j<=#ps && (q%ps[j]==0 || extra(kind,a/q,ps[j])!=0),j++);
    if(j>#ps,listput(left,a),hist[j]++));
  print([kind,q,cnt,hist,Vec(left)]);require(#left==0,"unresolved denominators")
};
test(1,265);test(2,53);test(2,265);
