\\ For each B, eliminate the entire rational lambda-line using the critical values.
require(ok,msg)=if(!ok,error(msg));
D=x^12-33*x^8-33*x^4+1;
effective(B)={my(g=gcd(D,B^6)); [D/g,B^6/g,poldegree(g)]};

exceptional(B)={
  my(data=effective(B),n=data[1],q=data[2]);
  my(j=deriv(n)*q-n*deriv(q));
  j/=gcd(j,deriv(j));
  j/=gcd(j,q);
  my(v=polresultant(j,n-y*q,x));
  if(!poldegree(v),return([]));
  my(shared=gcd(v,subst(v,y,-y)));
  if(poldegree(shared)<2,return([]));
  my(fs=factor(shared)[,1],ans=List());
  for(i=1,#fs,
    my(f=fs[i]);
    if(poldegree(f)!=2 || polcoef(f,1)!=0,next);
    my(c=-polcoef(f,0)/polcoef(f,2),root);
    if(c>0 && ispower(6912/c,4,&root),listput(ans,root))
  );
  Vec(ans)
};

ramification(B,k)={
  my(data=effective(B),n=data[1],q=data[2],f=factor(k^4*n^2-6912*q^2),count=0);
  for(i=1,matsize(f)[1],count+=(f[i,2]%2)*poldegree(f[i,1]));
  count+2*data[3]
};

scan()={
  my(cs=Set(concat(vector(13,j,j-7),[-53,53])),counts=[0,0],hits=List());
  for(i=1,#cs,for(j=1,#cs,for(k=1,#cs,
    my(a=cs[i],b=cs[j],c=cs[k]);
    if(a<0 || (a==0 && (b<0 || (b==0 && c<=0))) || gcd([a,b,c])!=1,next);
    my(B=a*x^2+b*x+c,region=1+(vecmax(abs([a,b,c]))==53),h=exceptional(B));
    counts[region]++;
    for(t=1,#h,listput(hits,[a,b,c,h[t],ramification(B,h[t])]))
  )));
  my(want=[[0,1,0,1,8],[1,0,-1,8,8],[1,0,1,8,8]]);
  require(counts==[865,576] && Set(Vec(hits))==Set(want),"unexpected census");
  print("Denominator counts (height <=6, shell with a coefficient +-53): ",counts);
  print("All exceptional [a,b,c,abs(lambda),ramification]: ",Vec(hits));
};
scan();

\\ Hurwitz controls independent of critical-value elimination.
F(z)=z^3-36*z;
require(F((x^4+1)/x^2)==D/x^6,"old E map");
for(e=-1,1,if(!e,next);my(B=x^2+e,r=-2*(x^4-6*e*x^2+1)/B^2);require(F(r)==64*D/B^6,"old transformed E map"));
require(gcd(D,53*x^2+1)==1 && ramification(53*x^2+1,1/53)==24,"denominator-53 connected genus-ten example");
require(ramification(x^2+2*x-1,1/53)==24,"overlap of B with seed roots");

\\ Complete box via t -> -t and t -> 1/t in the binary quadratic.
full_box(k)={
  my(visited=0,total=0,hits=List());
  for(a=0,k,for(b=0,k,for(c=-a,a,
    if(gcd([a,b,c])!=1,next);
    my(orbit=Set([[a,b,c],[a,-b,c],[c,b,a],[c,-b,a],[-a,-b,-c],[-a,b,-c],[-c,-b,-a],[-c,b,-a]]));
    visited++;total+=#orbit/2;
    my(B=a*x^2+b*x+c,h=exceptional(B));
    if(#h,listput(hits,[a,b,c,h]));
  )));
  my(independent=sum(d=1,k,moebius(d)*((2*(k\d)+1)^3-1))/2);
  require(total==independent,"primitive cube count by Mobius inversion");
  require(visited==130879 && total==512929,"height 53 orbit count");
  require(Vec(hits)==[[0,1,0,[1]],[1,0,-1,[8]],[1,0,1,[8]]],"height 53 exceptional pairs");
  print("Height 53: ",visited," symmetry representatives, ",total," primitive denominators, ",Vec(hits))
};
full_box(53)
