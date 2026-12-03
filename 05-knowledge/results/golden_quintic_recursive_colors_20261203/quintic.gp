\\ Exact, finite controls for QUINTIC.md. Errors terminate GP with nonzero status.
check(ok, msg) = if(!ok, print("FAILED ", msg); quit(1));
dick(n, a) = {
  my(t=2, u=a, v);
  for(i=1,n, v=t; t=u; u=a*u-v);
  t
};
factor_shape(pol, p) = {
  my(tab=factormod(pol,p));
  vector(matsize(tab)[1],i,[poldegree(tab[i,1]),tab[i,2]])
};
fib_rank(p) = {
  my(a=0,b=1,t);
  for(n=1,2*p+1, t=a; a=b; b=(b+t)%p; if(a==0, return(n)));
  error("zero outside finite search")
};
{
  my(f=dick(5,x)-3, nf=nfinit(f), theta=Mod(x,f), eta=theta^2-2);
  my(p0=[2,3,5,7,113], testp=[2,3,7,113], roots=[1,0,4,66], p,k,t,v,r);
  check(polisirreducible(f) && poldisc(f)==5^7 && nf.disc==5^7, "field discriminant");
  check(polgalois(f)[1]==20, "Galois order");
  check(polredabs(f)==x^5+5*x^3+5*x-1, "LMFDB normalization");
  check(dick(5,eta)==7 && 3*theta==(eta+2)*(eta^2-eta-1), "doubling and inverse");
  check(factor_shape(dick(5,x)-7,3)==[[1,1],[2,2]],"index-prime hostile");
  for(i=1,#testp,
    p=testp[i];
    check(factor_shape(f,p)==[[1,1],[4,1]],["1,4",p]);
    check(lift(polrootsmod(f,p)[1])==roots[i],["root",p]);
  );
  check(factor_shape(f,5)==[[1,5]],"totally ramified at 5");
  check(factor_shape(f,11)==[[5,1]],"translation at 11");
  check(factor_shape(f,19)==[[1,1],[2,1],[2,1]],"involution at 19");
  check(factor_shape(f,211)==vector(5,i,[1,1]),"split at 211");
  check(vector(#p0,i,fib_rank(p0[i]))==[3,4,5,8,19],"Fibonacci zero ranks");
  my(indices=[1,2,3,4,5,7,8,9,15,19,112,113],q);
  for(i=1,#indices,
    k=indices[i]; t=dick(k,3); v=dick(k,theta);
    q=dick(5,x)-t;
    check(dick(5,v)==t,["composition",k]);
    if(k%5,
      check(poldegree(minpoly(v))==5 && poldisc(q)==5^7*fibonacci(2*k)^4,["order index",k]),
      check(lift(v)==dick(k/5,3) && polisirreducible(q/(x-lift(v))),["collapse",k])
    );
  );
  my(raybase=bnfinit(polcyclo(5)),P=idealprimedec(raybase,5)[1]);
  check(raybase.no==1 && raybase.disc==125, "cyclotomic base");
  check(vector(4,i,bnrinit(raybase,idealpow(raybase,P,i)).no)==[1,1,1,5], "ray groups");
  my(z23=2*theta^3+theta^2-4*theta+2,z113=2*theta^4-9*theta^2-2*theta+8);
  my(base=theta-1);
  check([norm(base),norm(theta),norm(theta+2),norm(eta)]==[2,3,5,7],"four prime norms");
  check(norm(theta*(theta+2))==15 && norm(base^4*eta)==112 && norm(2/base*eta)==112,"composite norms");
  check(polresultant(f,x^4-2)==23*113 && z23*z113==theta^4-2,"two-prime resultant and factors");
  check([norm(z23),norm(z113)]==[23,113],"two prime generators");
  check(Mod(66,113)^4==2 && Mod(66,113)^28==15 && znorder(Mod(66,113))==112,"factor rotation");
  check(Mod(8,23)^4==2 && znorder(Mod(8,23))==11,"other branch");
  my(ideals=ideallist(nf,113,4), ns=[8,9,15,16,112,113]);
  check(vector(#ns,i,#ideals[ns[i]])==[1,1,1,2,2,1],"direct ideal enumeration");
  print("PASS: field, two integral models, local prime types, collapse, surviving indices, ray groups, ideal counts.");
}
