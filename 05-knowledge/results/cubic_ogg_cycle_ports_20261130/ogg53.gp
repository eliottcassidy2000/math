\\ All good reductions at 53 in the normalized ordered-four-rational-branch chart.
p=53; D=x^12-33*x^8-33*x^4+1; seed=hyperellcharpoly(Mod(1,p)*D);
target=x^2-14*x+p;
{
  my(full=List(),hits=List(),count=0,P,Q,f,g,H,L);
  for(c=0,p-1,
    if(c==p-1 || c==p-2,next);
    P=Mod(1,p)*x^2*(2*c+3-(c+2)*x); Q=Mod(1,p)*(c*x+1);
    f=P^12-33*P^8*Q^4-33*P^4*Q^8+Q^12;
    if(poldegree(f)!=36 || poldegree(gcd(f,f'))>0,error("unexpected bad reduction"));
    count++; g=f^((p-1)/2); H=matrix(17,17,i,j,polcoef(g,p*i-j));
    if(valuation(charpoly(H),Mod(1,p)*(x-14))<4,next);
    listput(full,c); L=hyperellcharpoly(f);
    if(L%seed,error("missing old Jacobian"));
    if((L/seed)%target==0,listput(hits,c))
  );
  if(count!=51 || Vec(full)!=[22,31,40,43,50] || #hits,error("local census failed"));
  if(valuation(seed,target)!=3,error("old positive control failed"));
  print([count,Vec(full),Vec(hits)])
}
