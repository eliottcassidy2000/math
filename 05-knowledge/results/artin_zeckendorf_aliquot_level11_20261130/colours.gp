\\ From the result directory: gp -fq colours.gp

E = ellinit([0,-1,1,-10,-20]);
G = ellinit([0,-1,1,0,0]);
check(pred, msg) = if(!pred, error(msg));

check(vecmax(ellisomat(E,5,1)[2])==25,"rational isogeny degree");

overorders(D) = {
  my(h=1);
  for(d=1,sqrtint(-D), if(D % d^2 == 0, h *= polclass(D/d^2)));
  h;
};

colourprimes(k, verbose) = {
  my(D=1-4*k, h=overorders(D));
  my(common=gcd(numerator(subst(h,x,E.j)), numerator(subst(h,x,G.j))));
  my(factors=factor(abs(common)), hits=List());
  for(i=1,matsize(factors)[1],
    my(p=factors[i,1]);
    check(isprime(p), "prime divisor certification");
    if(p != 11 && ellap(E,p)^2-4*p == D, listput(hits,p));
  );
  if(verbose, print(k, " candidates ", factors[,1]~, " realized ", Vec(hits)));
  Vec(hits);
};

{found=List(); for(k=1,25,
  v=colourprimes(k,0); if(#v,listput(found,[k,v])));
 check(Vec(found)==[[3,[3]],[5,[5]],[19,[31]],[23,[23]]], "small colour spectrum");
 print("All realized negative colour weights of magnitude <=25: ",Vec(found))}
{for(i=1,9,k=[1,2,3,5,11,17,41,19,243][i]; colourprimes(k,1))}
check(colourprimes(243,0)==[353], "colour 243");
check(polclass(-11)==x+32768,"class polynomial");
{forprime(p=2,500,if(p!=11,a=ellap(E,p);if(a%2,
 c=(3-a)/2; t=(a^2-1)/4-p;
 check(p==5 || ispower(Mod(a^2-4*p,25),2),"25-isogeny discriminant"); M=[1-c,1;t,2-c];
 A=1; B=a; for(m=0,12,check((M^(m+1))[1,2]==A,"local power"); z=a*B-p*A; A=B; B=z)
 )))}
{C=[1,1;-3,2]; for(m=0,32,
 s=sum(j=0,m,binomial(m,j)*(-2)^(m-j)*(C^j)[1,1]);
 check(s==((C-2*matid(2))^m)[1,1],"marked cycle-packing identity"))}
{A=1; B=0; for(m=0,16,
 check(A^2+A*B+3*B^2==3^m && gcd(A,B)==1,"ribbon norm");
 old=A; A=-A-3*B; B=old)}
{for(m=1,7, N=3^m; reps=0; primitive=0;
 for(y=-sqrtint(4*N\11),sqrtint(4*N\11),
  delta=4*N-11*y^2;
  if(issquare(delta,&r) && (r-y)%2==0,
   forstep(x=(-r-y)/2,(r-y)/2,max(r,1),reps++; primitive+=(gcd(x,y)==1))
  ));
 check(reps==2*(m+1) && primitive==4,"norm solutions"))}
