\\ Rational cubic covers with the three-cycle as deck transformation.
\\ Run gp -s 64M -fq cubic.gp. The cache keys are reductions modulo a prime.

seed=x^12-33*x^8-33*x^4+1;
target=ellinit([-36,0]);
numerator_trace=9*x*(x^2-1);
denominator_trace=9*x^2-1;
trace_map=numerator_trace/denominator_trace;
rotation=(x-1)/(3*x+1);
require(ok,msg)=if(!ok,error(msg));
require(subst(trace_map,x,rotation)==trace_map,"invariance");
require(x+rotation+subst(rotation,x,rotation)==trace_map,"three-sheet trace");
require(deriv(trace_map)==9*(3*x^2+1)^2/denominator_trace^2,"ramification");
cache=Map();
locals(a,b,p)={
  \\ Both maps are odd and D is even. Independent signs of A,B preserve the model up to u -> -u.
  my(key=[min(a%p,(-a)%p),min(b%p,(-b)%p),p],data);
  if(mapisdefined(cache,key,&data),return(data));
  my(v=Mod(1,p)*denominator_trace,u=a*v+Mod(b,p)*numerator_trace);
  my(model=u^12-33*u^8*v^4-33*u^4*v^8+v^12);
  if(poldegree(model)!=36 || poldegree(gcd(model,deriv(model)))>0,
    data=[-1,0],
    my(total=hyperellcharpoly(model),old=hyperellcharpoly(Mod(1,p)*seed));
    my(parts=divrem(total,old),e=x^2-ellap(target,p)*x+p);
    require(parts[2]==0 && poldegree(parts[1])==24,"old factor or dimension");
    require(valuation(old,e)>=3,"old copies");
    data=[valuation(parts[1],e),parts[1]%e];
  );
  mapput(cache,key,data); data;
};
probe(a,b,test_primes,needed)={
  for(i=1,#test_primes,
    my(v=locals(a,b,test_primes[i])[1]);
    if(v>=0 && v<needed,return(i));
  );
  0;
};
test_primes=[7,11,13,17];
bound=24;
census(needed,expected)={
  my(tally=vector(#test_primes),left=List());
  for(a=0,bound,for(k=1,bound,
    my(j=probe(a,265*k,test_primes,needed));
    if(j,tally[j]++,listput(left,[a,k]));
  ));
  if(#expected,require(tally==expected && !#left,"cubic census"));
  print("tested ",(bound+1)*bound," tally ",tally," survivors ",Vec(left));
};
print("A=0, B=265 at 11 and 23: ",locals(0,265,11)," ",locals(0,265,23));
require(locals(0,265,23)[1]==2 && locals(0,265,11)==[0,10001127951936],"opposite local controls");
census(2,[49,438,106,7]);
\\ A non-Galois polynomial cubic allows a single new rational map.
numerator_trace=x^3-3*x;
denominator_trace=1;
cache=Map();
test_primes=[7,11,13];
print("Non-Galois cubic: ");
census(1,[49,478,73]);
