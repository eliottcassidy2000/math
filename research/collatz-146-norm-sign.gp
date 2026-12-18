\\ PARI/GP 2.17.2. Run: gp -fq collatz-146-norm-sign.gp
\\ bnfinit finds candidates; only the integer/ideal assertions certify them.
default(parisizemax,1200000000);
default(realprecision,60);
C=2^146; D=(C+3)/7; N=(47*C+253)/63; K=(1-D)/4;
P=x^2-x+K; nf=nfinit(P);
if(nf.disc!=D || nf.zk!=[1,x],error("Unexpected field or basis"));
if(D!=181*160117*439708952144660222372920943482895053,error("D factorization"));
if(N!=411958286153*5074969037407*31830981909558031157,error("N factorization"));
if(!vecprod(vector(6,i,isprime([181,160117,439708952144660222372920943482895053,411958286153,5074969037407,31830981909558031157][i]))),error("Prime certification"));
R=[19864875211981768429071999560028602345168385,51760969264369690705413674519760419742836116,21970664598113189825082017683696714185871026,53866758650501112101423692643428531583538757];

coeffs(a)=if(type(a)=="t_COL",[a[1],a[2]],[a,0]);
anorm(v)=v[1]^2+v[1]*v[2]+K*v[2]^2;
nsign(F)={my(s=1);for(j=1,matsize(F)[1],if(sign(anorm(coeffs(F[j,1])))<0 && F[j,2]%2,s=-s));s};
adddiv(M,a,e)={my(f=idealfactor(nf,a),k,q,v);for(j=1,matsize(f)[1],q=f[j,1];if(!isprime(q[1]),error("Nonprime support"));k=Str(idealhnf(nf,q));v=0;mapisdefined(M,k,&v);mapput(M,k,v+e*f[j,2]))};
checkdiv(F,id)={my(M=Map(),V);for(j=1,matsize(F)[1],adddiv(M,F[j,1],F[j,2]));adddiv(M,id,-1);V=Mat(M);sum(j=1,matsize(V)[1],V[j,2]!=0)==0};
res5(F)={my(v=0,r=Mod(1,5),a,j,k,e);for(j=1,matsize(F)[1],a=coeffs(F[j,1]);a=a[1]+a[2]*(1+sqrt(D+O(5^80)))/2;k=valuation(a,5);e=F[j,2];v+=k*e;r*=Mod(lift(a/5^k),5)^lift(Mod(e,4)));if(v!=0,error("Wrong evaluation valuation"));lift(r)};

B=bnfinit(P,1);
U=bnfunits(B)[1][1];
if(!checkdiv(U,matid(2)) || nsign(U)!=1,error("Bad positive-norm unit"));
u5=res5(U);
if(u5!=2 && u5!=3,error("Need a nonsquare mod 5"));
print("Verified norm-one unit, nonsquare residue ",u5," mod 5");
{
  for(j=1,4,
    if(Mod(R[j],N)^2!=Mod(D,N),error("Bad splitting root"));
    id=idealhnf(nf,N,2*x-1-R[j]);
    if(idealnorm(nf,id)!=N,error("Bad target index"));
    a=bnfisprincipal(B,id,5);
    if(a[1]!=[0,0]~,error("Search failed to return principal comparison"));
    if(!checkdiv(a[2],id) || nsign(a[2])!=-1,error("Target verification failed"));
    print("Verified target ",j," with norm -N");
  )
}
quit;
