\\ The driver supplies chartlist and starts. All curve arithmetic is over F_p.
D=x^12-33*x^8-33*x^4+1;
E=ellinit([-36,0]);
pr=[7,11,13,17,19,23,29,31,37,41,43,47,53];

profile(a,b,c,k,p)={
  my(scale=(c-b)/(c-a),num=x^2*(2*k+3-(k+2)*x),den=k*x+1);
  my(pair=[b*num-scale*a*den,num-scale*den]);
  pair=pair*denominator(pair);
  pair=pair/content(pair);
  my(P=Mod(1,p)*pair[1],Q=Mod(1,p)*pair[2]);
  if(max(poldegree(P),poldegree(Q))<3 || poldegree(gcd(P,Q))>0,return(-1));
  my(model=P^12-33*P^8*Q^4-33*P^4*Q^8+Q^12);
  if(poldegree(model)!=36 || poldegree(gcd(model,model'))>0,return(-1));
  my(old=hyperellcharpoly(Mod(1,p)*D),L=hyperellcharpoly(model));
  if(L%old,error("missing old Jacobian"));
  valuation(L/old,x^2-ellap(E,p)*x+p)
};

first_exclusion(v)={
  for(i=1,#pr,if(profile(v[1],v[2],v[3],v[4],pr[i])==0,return(pr[i])));
  0
};

{
  my(hist=Map(),hits=List());
  for(i=1,#chartlist,
    my(v=chartlist[i],p=first_exclusion([v[1],v[2],v[3],v[5]]),n=0);
    if(!p,listput(hits,v));
    mapisdefined(hist,p,&n); mapput(hist,p,n+1)
  );
  if(#hits || mapget(hist,11)!=50 || mapget(hist,13)!=2,error("prime quartet census"));
  print("Prime quartet exclusions: ",hist)
}

{
  my(rows=List(),good=List());
  for(i=1,#starts,
    my(v=starts[i]);
    for(j=1,6,
      my(k=[53,103/2,50,51,52,1/53][j],p=first_exclusion(concat(v,k)));
      listput(rows,[i,k,p]); if(!p,error("surviving deformation"));
      if(j<=3,listput(good,[i,k,profile(v[1],v[2],v[3],k,53)]))
    )
  );
  print("Deformed quartet exclusions: ",Vec(rows));
  print("Good cusp excess at 53: ",Vec(good))
}
