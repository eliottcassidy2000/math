\\ Exact column and row nullities for the 5-twisted Tate family.
default(parisize,250000000);
ck(b,s)=if(!b,print("Certificate failure: ",s);quit(1));
gold=bnfinit(x^2-x-1);
ph=Mod(x,x^2-x-1);
h(a,b)=a^3-8*a^2*b+5*a*b^2+b^3;
divs(n)=Vec(factor(abs(n))[,1]);
primeUnit(q)={my(al=nfbasistoalg(gold,bnfisprincipal(gold,idealprimedec(gold,q)[1])[2])); al/subst(lift(al),x,1-ph)}
reduceUnit(w,m)=Mod(Mod(1,m)*lift(w),Mod(1,m)*(x^2-x-1));
row(A,q)={
  my(m=if(q==7,49,q), e=if(q==7,8,(q-kronecker(q,5))/7));
  my(vals=apply(w->reduceUnit(w,m)^e,A), nz=select(v->v!=1,vals));
  if(!#nz,return(vector(#A)));
  my(basis=nz[1],powers=vector(7,i,basis^(i-1)));
  ck(basis^7==1,"cyclic test row");
  vector(#A,i,select(j->powers[j]==vals[i],[1..7])[1]-1)
}
selmer(a,b)={
  ck(gcd(a,b)==1 && a*b*(a-b)!=0,"nonsingular reduced parameter");
  my(S=select(q->kronecker(q,5)==1,divs(a*b*(a-b))));
  my(R=select(q->q>7 && (q-kronecker(q,5))%7==0,divs(h(a,b))));
  if((a-5*b)%7==0,R=concat(R,[7]));
  my(A=concat([ph+1],apply(primeUnit,S)), rows=apply(q->row(A,q),R));
  my(M=matrix(#R,#A,i,j,rows[i][j]), rk=matrank(Mod(1,7)*M));
  [#A-rk,#R-rk,S,R,M]
}
tate(t)={my(c=t*(t-1),v=t*c);ellinit([1-c,-v,-v,0,0])}
ck(selmer(2,1)[1..2]==[0,0] && selmer(5,1)[1..2]==[0,0],"failed unit");
ck(selmer(6,5)[1..2]==[1,0] && selmer(11,1)[1..2]==[2,0],"Mordell-Weil and Sha");
{for(a=2,70,for(b=1,min(a-1,10),if(gcd(a,b)>1,next);
  my(t=a/b,E=tate(t),A=elltwist(E,5),B=elltwist(ellinit(ellisogeny(E,[0,0],1)),5));
  my(v=selmer(a,b), diff=valuation(ellglobalred(A)[3]/ellglobalred(B)[3],7)+((a-5*b)%7!=0));
  ck(v[1]-v[2]==diff,"independent Tamagawa ratio");
  my(col=if(#v[4],v[5][,1],[])); my(F=x^7-7*x^5+14*x^3-7*x-3);
  ck((!#select(z->z!=0,col))==(!(a%7==5*b%7) && !#select(q->q>7 && polisirreducible(Mod(1,q)*F),v[4])),"golden column")
))}
for(i=1,3,my(t=[233,466,1631][i]);print("t=",t," dimensions, split columns, test places, matrix: ",selmer(t,1)));
for(i=1,3,my(t=[65537,131074,458759][i]);print("t=",t," dimensions, split columns, test places, matrix: ",selmer(t,1)));
A=ellminimalmodel(elltwist(tate(131074),5));
ck(ellrank(A)[1..3]==[0,0,2],"rank zero at double the Fermat switch prime");
ck(ellrank(ellminimalmodel(elltwist(tate(466),5)))[1..2]==[0,2],"rank bounds at twice 233");
print("At 131074 the 2-descent upper bound is zero, so the two-dimensional dual Selmer lies in Sha.");
{my(hits=List(),total=0); forprime(p=11,5000,total++;
  if(apply(t->selmer(t,1)[1..2],[p,2*p,7*p])==[[0,0],[2,0],[0,0]],listput(hits,p)));
  ck(total==665 && Vec(hits)==[233,2647,3761],"prime-scale census");
  print("Exact prime-scale pattern through 5000: ",Vec(hits)," among ",total," primes");
}
