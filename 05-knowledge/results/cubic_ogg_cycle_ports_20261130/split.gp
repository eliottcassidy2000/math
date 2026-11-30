\\ Run gp -s 192M -fq split.gp.
D=x^12-33*x^8-33*x^4+1;
E=ellinit([-36,0]); l0=1121/96; l1=1189/144;
check(ok,msg)=if(!ok,error(msg));
d=Mod(y,y^2-2); Cd=2952*d-4176;
check(l0+l1*d==36/Cd^2,"tail parameter");
nume(v)=x^3+6*x-v*(l0*x-2*l1);
deno(v)=3*x^2+2+v*(l1*x-l0);
for(v=0,1,check(nume(v)-d*deno(v)==(x-d)*((x-d)^2-v*(l0+l1*d)),"split branch identity linear in v"));
{
  my(n=nume(y),q=deno(y));
  check(polresultant(n,q,x)==(841*y-288)*(1681*y-576)*(y^2-15496704*y+5308416)/1719926784,"degree");
  check(poldisc(n'*q-n*q',x)==-y^2*(841*y-288)*(1681*y-576)*(y^2-15496704*y+5308416)*(1413721*y^2+968544*y-497664)/6847565144260608,"simple critical points");
}
passed=Map();
local_count(z,p)={
  my(key=[p,z^4%p],v);if(mapisdefined(passed,key,&v),return(v));
  my(w=Mod(z,p)^4,q=deno(w),t=nume(w)-q,f=t^12-33*t^8*q^4-33*t^4*q^8+q^12);
  if(poldegree(f)<35 || poldegree(gcd(f,f'))>0,v=-1,
    my(total=hyperellcharpoly(f),old=hyperellcharpoly(Mod(1,p)*D));
    check(total%old==0,"old polynomial does not divide");
    v=valuation(total/old,x^2-ellap(E,p)*x+p);
  );
  mapput(passed,key,v);v
};
pp=[7,11,13,17,19,23,29,31,37,41,43,47,59,61,67,71,73];
audit(mult,B)={
  my(hist=vector(#pp),left=List());for(n=1,B,
    my(j=1);while(j<=#pp && local_count(mult*n,pp[j])!=0,j++);
    if(j>#pp,listput(left,n),hist[j]++)
  );print([mult,B,hist,Vec(left)]);hist
};
check(audit(265,128)==[0,93,22,0,11,2,0,0,0,0,0,0,0,0,0,0,0],"split 128 census");
check(audit(265*7*11*13*17*19,64)==[0,0,0,0,0,35,24,3,2,0,0,0,0,0,0,0,0],"split 64 census");
print("z=265 (p,extra, -1 for singular): ",vector(7,j,[pp[j],local_count(265,pp[j])]));
