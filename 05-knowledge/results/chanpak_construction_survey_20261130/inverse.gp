\\ PARI/GP. Run gp -fq inverse.gp, or load it and call inverse(midpoint, sign).
\\ The sign is the half gain from the printed host orientation to its flip.
inverse(m,g,verbose=0)={
  my(N=m^2-m*g+10*g^2, fac=factor(N), ds=divisors(fac));
  my(counts=vector(4), candidates=List(), viable=List());
  if(abs(g)!=1,error("unit half gain required"));
  for(i=1,matsize(fac)[1],if(!isprime(fac[i,1]),error("unproved factor")));
  for(i=1,#ds,
    my(d=ds[i], v);
    if(d%2==0,next);
    v=qfbsolve(Qfb(5,-22,32),d,1);
    for(j=1,#v,forstep(s=-1,1,2,
      my(h=s*v[j][1],q=s*v[j][2],k,r);
      if(h<=0 || q<h,next);
      counts[1]++;
      k=((m+5*g)*h-16*g*q)/d;
      r=((2*q-h)*m+4*q*g)/d;
      if(denominator(k)!=1 || denominator(r)!=1 || k<=0 || r<k,next);
      counts[2]++;
      if(h%2==0 || k%2==0,next);
      counts[3]++;
      if((q%2 && [h,q]!=[1,1]) || (r%2 && [k,r]!=[1,1]),next);
      counts[4]++;
      listput(candidates,[h,q,k,r]);
      \\ n <= floor(2q/h - 1), with h <= n!, and similarly for the other port.
      \\ Capping the factorial argument at the bit length is sufficient:
      \\ for positive h, (floor(log2(h))+1)! >= h.
      if(h>min(2*q\h-1,logint(h,2)+1)! || k>min(2*r\k-1,logint(k,2)+1)!,next);
      listput(viable,[h,q,k,r]);
    ))
  );
  if(verbose,print("g=",g," factors=",Mat(fac)," counts=",counts);
             print("arithmetic=",Vec(candidates)," after cut=",Vec(viable)));
  Vec(viable)
}
{
  my(E=2^60*(2^61-1));
  forstep(g=-1,1,2,if(inverse(E,g,1)!=[],error("unexpected candidate")));
  if(!setsearch(Set(inverse(626512,-1)),[91,628,5,64]),error("lost witness"));
}
