\\ Driven by python3 cubic_census.py in this directory.
D=x^12-33*x^8-33*x^4+1;
E=ellinit([-36,0]);
check(ok,msg)=if(!ok,error(msg));
increment(hist,key)={my(n=0);mapisdefined(hist,key,&n);mapput(hist,key,n+1);hist};
pull(N,Q)=N^12-33*N^8*Q^4-33*N^4*Q^8+Q^12;
new_multiplicity(f,p)={
  my(total=hyperellcharpoly(f),old=hyperellcharpoly(Mod(1,p)*D));
  check(total%old==0,"old factor");
  valuation(total/old,x^2-ellap(E,p)*x+p);
};
check(new_multiplicity(Mod(1,7)*subst(D,x,x^3),7)==2,"positive local control");
scan5()={
  my(hist=Map(),raw=0,nmaps=0);
  for(i=1,#five,
    my(r=five[i],N=Mod(1,5)*Polrev(r[1..4]),Q=Mod(1,5)*Polrev(r[5..8]));
    if(max(poldegree(N),poldegree(Q))!=3 || poldegree(gcd(N,Q))>0,next);
    my(f=pull(N,Q),g=gcd(f,f'),cat=poldegree(g),m=-1);
    check(poldegree(f)==36,"seed has no rational root at infinity");
    nmaps++;raw+=r[9];
    if(poldegree(gcd(g,g'))>0,
      check(cat==4 && poldegree(gcd(g,g'))==2 && r[9]==40,"two cyclic triple contacts");
      check(new_multiplicity(f/(g/gcd(g,g'))^2,5)==0,"triple main component");
      cat=-1,
      m=new_multiplicity(f/g^2,5)
    );
    hist=increment(hist,[cat,m,r[9]<120])
  );
  check(nmaps==645 && raw==75000,"complete reduced maps");
  check(Vec(hist)==[[-1,-1,1],[0,0,0],[0,0,1],[2,0,0]],"five keys");
  check(Vec(Mat(hist)[,2])==[18,507,12,108],"five histogram");
  print("F5: ",raw," degree-three maps; ",nmaps," source orbits; triple/noncyclic-smooth/cyclic-smooth/nodal = 18/507/12/108.")
};
hermite(a,b,c,d)=(b-2*d)+(3*a/2+c)*x+(b/2+3*d)*x^2+(2*c-a)*x^3/4;
scan53()={
  my(p=53,hist=Map(),nmaps=0,raw=0,roots=Set([x^2+2*x+52]));
  my(iunit=sqrt(Mod(-1,p)),work=List(roots),k=1);
  while(k<=#work,
    my(q=Mod(1,p)*work[k],arr=[subst(q,x,iunit*x),(x+1)^2*subst(q,x,(x-1)/(x+1))]);
    k++;for(j=1,2,my(t=lift(arr[j]/pollead(arr[j])));if(!setsearch(roots,t),roots=setunion(roots,[t]);listput(work,t)))
  );
  check(#roots==6 && Mod(1,p)*prod(j=1,6,roots[j])==Mod(1,p)*D,"all seed pair targets");
  for(k=1,#fiftythree,
    my(q=fiftythree[k],Q=Mod(1,p)*Polrev(q[1..4]),N=Mod(1,p)*hermite(q[1],q[2],q[3],q[4]),T=N-Q);
    if(max(poldegree(N),poldegree(Q))!=3 || poldegree(gcd(N,Q))>0,next);
    my(f=pull(T,Q)/(x^2-2)^2);
    check(poldegree(f)==32 && poldegree(gcd(f,f'))==0,"smooth normalized genus 15");
    my(pw=f^26,H=matrix(15,15,i,j,polcoef(pw,53*i-j)),n=valuation(charpoly(H),x-Mod(14,p)));
    check(n>=3,"old ordinary roots");
    if(n>3,check(new_multiplicity(f,p)==0,"exact confirmation"));
    hist=increment(hist,[n>3,q[5]]);nmaps++;raw+=q[5]
  );
  check(nmaps==2757 && raw==2754*54+3*18,"53 marked chart");
  check(Vec(Mat(hist)[,2])==[3,2714,40],"53 histogram");
  print("F53: ",nmaps," marked cubic orbits; ",raw," projective denominator vectors; 40 smooth auxiliary checks, zero new rational elliptic factors.")
};
scan5();
scan53();
