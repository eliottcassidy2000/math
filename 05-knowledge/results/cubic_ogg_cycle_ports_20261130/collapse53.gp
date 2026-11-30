\\ gp -s 128M -fq collapse53.gp
D=x^12-33*x^8-33*x^4+1;
E=ellinit([-36,0]);
p=53;a=ellap(E,p);
pos=List();
require(ok,msg)=if(!ok,error(msg));
ht(n,d)=n^12-33*n^8*d^4-33*n^4*d^8+d^12;
classify()={
 my(h1=0);
 for(r=0,p-1,for(s=r+1,p,
  my(n=if(s==p,x+r,r-s*x)*Mod(1,p),q=if(s==p,1,1-x),f=ht(n,q));
  my(C=f^((p-1)/2), A=matrix(6,6,i,j,polcoef(C,(p*(3*i-2)-(3*j-1))/3)),B=matrix(6,6,i,j,polcoef(C,(p*(3*i-1)-(3*j-2))/3)));
  if(matdet(A*B-a^2*matid(6)),next);h1++;
  my(F=hyperellcharpoly(subst(f,x,x^3)),old=hyperellcharpoly(Mod(1,p)*D),L=F/old);
  if(type(L)!="t_POL",error("old lost"));
  my(m=valuation(L,x^2-a*x+p));
  if(m,listput(pos,[r,s,m]))
 ));
 require(h1==72 && !#pos,"split total ramification census");
 print("Split double-triple classes, Hasse-Witt candidates, exact hits: ",[1431,h1,#pos]);
};
classify();

ap=a;
twists()={
  my(g=ffgen(Mod(1,p)*(x^2-2),'g),elts=List(),cs=List());
  for(i=0,p-1,my(v=((1+i*g)/(1-i*g))^18);
    if(!setsearch(Set(Vec(elts)),v),listput(elts,v);listput(cs,i)));
  Vec(cs)
};
cs=twists();print("cs ",cs);require(#cs==3,"cubic classes");
run()={
 my(all=0,skip=0,screen=0,hit=List(),old=hyperellcharpoly(Mod(1,p)*D),atar=x^2-ap*x+p);
 my(real=x^3+6*x,imag=3*x^2+2);
 for(j=1,#cs,
  my(c=cs[j],N=real+2*c*imag,V=imag+c*real);
  for(a=0,p-1,for(b=1,(p-1)/2,
   if(poldegree(gcd(Mod(1,p)*D,(x-a)^2-2*b^2))>0,skip++;next);
   all++;
   my(f=ht(Mod(1,p)*(a*V+b*N),Mod(1,p)*V));
   require(poldegree(f)==36 && poldegree(gcd(f,f'))==0,"bad smooth reduction");
   my(C=f^((p-1)/2),H=matrix(17,17,i,k,polcoef(C,p*i-k)),L=charpoly(H),m=valuation(L,Mod(1,p)*(x-ap)));
   require(m>=3,"Hasse-Witt misses old copies");
   if(m<5,next);
   screen++;my(Z=hyperellcharpoly(f),v=valuation(Z/old,atar));
   if(v,listput(hit,[c,a,b,v]));
  ))
 );
 require(all==4116 && skip==18 && screen==0 && !#hit,"conjugate total ramification census");
 print("Conjugate smooth, seed overlaps, preliminaries, exact hits: ",[all,skip,screen,#hit]);
};
run();
