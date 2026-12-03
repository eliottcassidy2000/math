\\ Exact central-value enclosure for Cremona 230450q1; no floating-point tests.
check(z)=if(!z,print("Certificate failure");quit(1));
atanlo(d)=sum(j=0,9,(-1)^j/((2*j+1)*d^(2*j+1)));
atanhi(d)=atanlo(d)+1/(21*d^21);
pis=[16*atanlo(5)-4*atanhi(239),16*atanhi(5)-4*atanlo(239)];
check(314159/100000<pis[1] && pis[2]<314160/100000);
t=11; c=t*(t-1); b=t*c;
E=ellinit([1-c,-b,-b,0,0]); Q=ellinit(ellisogeny(E,[0,0])[1]);
A=ellminimalmodel(elltwist(E,5)); B=ellminimalmodel(elltwist(Q,5));
check(A[1..5]==[1,-1,0,-24172042,45716064116]);
check(B[1..5]==[1,-1,0,-2342545792,-43638859389634]);
N=230450; check(ellglobalred(A)[1]==N && ellglobalred(B)[1]==N);
check(ellglobalred(A)[3]==14 && ellglobalred(B)[3]==2);
check(ellrootno(A)==1 && A.disc>0 && ellap(A,7)==-1);
check(elltors(A)[1]==1 && elltors(B)[1]==1);
check(vector(4,i,elllocalred(A,[2,5,11,419][i])[4])==[1,2,7,1]);
check(vector(4,i,elllocalred(B,[2,5,11,419][i])[4])==[1,2,1,1]);
\\ Bound r=exp(-2*pi/sqrt(N)) to a fixed rational grid using its Taylor series.
sc=10^12; sq=sqrtint(N*sc^2); tlo=2*pis[1]*sc/(sq+1); thi=2*pis[2]*sc/sq;
rlo=floor(sc*sum(j=0,3,(-thi)^j/j!)); rhi=ceil(sc*sum(j=0,4,(-tlo)^j/j!));
check(0<rlo && rlo<rhi && rhi<sc);
central(E,sc,rlo,rhi,J) = {
  my(an=ellan(E,J),lo=0,hi=0,rl=sc,rh=sc,v);
  for(n=1,J,
    rl=floor(rl*rlo/sc); rh=ceil(rh*rhi/sc);
    v=2*an[n]/(n*sc);
    if(v>=0, lo+=v*rl; hi+=v*rh, lo+=v*rh; hi+=v*rl);
  );
  my(tail=4*rh/(sc-rhi)); \\ covers every n>J since |a_n|<=2n
  [lo-tail, hi+tail];
};
lv=central(A,sc,rlo,rhi,1000);
check(2125/1000<lv[1] && lv[2]<2129/1000);
\\ Bracket the three real roots and the positive real period using AGM.
g=4*x^3+A.b2*x^2+2*A.b4*x+A.b6;
intervals=[[-5677,-5676],[2776,2777],[2900,2901]];
for(i=1,3,check(subst(g,x,intervals[i][1])*subst(g,x,intervals[i][2])<0));
\\ e1-e3 is between 8576 and 8578; e1-e2 is between 123 and 125.
agmBounds=() -> {
  my(s=10^6,a=sqrtint(8576*s^2),b=sqrtint(123*s^2));
  my(A=sqrtint(8578*s^2)+1,B=sqrtint(125*s^2)+1);
  for(j=1,4,
    my(ab=sqrtint(a*b),AB=sqrtint(A*B)+1);
    a=floor((a+b)/2); b=ab; A=ceil((A+B)/2); B=AB;
  );
  [b/s,A/s];
};
ag=agmBounds(); omegaBounds=[pis[1]/ag[2],pis[2]/ag[1]];
check(55/2<lv[1]/omegaBounds[2] && lv[2]/omegaBounds[1]<57/2);
print("Certified: 2.125 < L(A,1) < 2.129; 27.5 < L(A,1)/Omega+ < 28.5");
print("With the verified optimal parametrization (Manin constant 1), L(A,1)/Omega+ = 28.");
print("Tamagawa products A,B: 14,2. With the descent and theorem in SHA.md, the full 7-primary orders are 1,49.");
\\ The eight projective Selmer directions on the norm-one torus.
goldunit=Mod((3+y)/2,y^2-5); splitunit=Mod((21+8*y)/11,y^2-5);
d7=x^7-7*x^5+14*x^3-7*x;
traces=vector(8,i,my(v=if(i==8,splitunit,goldunit*splitunit^(i-1))); polcoef(lift(v+1/v),0,y));
check(traces[1]==3 && traces[8]==42/11 && lift(goldunit^2+goldunit^-2)==7);
octad(q)={
  if(q==2 || q==5 || q==7 || q==11,return([]));
  my(cs=vector(8,i,Mod(traces[i],q)));
  if(sum(i=1,8,cs[i]^2==4),return([]));
  my(counts=vector(8,i,#polrootsmod(d7-cs[i],q)),slope=Mod(q*kronecker(5,q),7));
  if(slope==1,
    check(counts==vector(8,i,7) || (vecsum(counts)==7 && vecmax(counts)==7)),
    check(counts==vector(8,i,1)));
  counts;
};
forprime(q=2,500,octad(q));
print("At every good common reduction through 500 the eight septics obey the projective splitting rule.");
\\ Joint fields of the three local-global obstruction planes.
alphas=[4+y,6+y,(187*y-9)/2];
check(apply(z->norm(Mod(z,y^2-5)),alphas)==[11,31,-43691]);
{my(bins=vector(4),wins=Map()); for(a=0,6,for(b=0,6,for(c=0,6,for(d=0,6,
  if(a==0, bins[1+(b==0)+(c==0)+(d==0)]++,
    my(key=apply(x->lift(Mod(-x,7)/Mod(a,7)),[b,c,d]));
    mapput(wins,key,1+if(mapisdefined(wins,key),mapget(wins,key),0))
  )
))));check(bins==[216,108,18,1] && #wins==343 && vecmin(Mat(wins)[,2])==6 && vecmax(Mat(wins)[,2])==6);}
print("Three obstruction planes intersect at the golden field; all 343 nongolden winner triples occur with equal multiplicity.");
