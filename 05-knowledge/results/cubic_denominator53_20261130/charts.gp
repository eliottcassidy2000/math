\\ Three separated marked sheets over the two conjugate seed points.
ck(x,msg)=if(!x,error(msg));
d=Mod(t,t^2-2); alpha=d-1; beta=-d-1;
seed(A,B)=A^12-33*A^8*B^4-33*A^4*B^8+B^12;
cmap(a,b,e)={
  my(f=(x-alpha)*(x-e*a*d)*(1-e*b*d*x),g=(x-beta)*(x+e*a*d)*(1+e*b*d*x));
  my(n=subst(liftall((alpha*g-beta*f)/(2*d)),t,0),q=subst(liftall((g-f)/(2*d)),t,0));
  ck(n-alpha*q==f && n-beta*q==g,"six marked labels");
  [n,q]
};
E=ellinit([-36,0]);D=seed(x,1);
Ep=ellinit([-36,0],53);P=[25/4,35/8]*Mod(1,53);
ck(ellorder(Ep,P)==10,"node order at 53");
print("node at 53: order ",ellorder(Ep,P),", 5P = ",lift(ellmul(Ep,P,5)));
\\ Each certified zero follows after exact old-factor removal at a good prime.
cache=Map();
extra(n,q,p)={
  n*=Mod(1,p);q*=Mod(1,p);
  my(f=seed(n,q));if(poldegree(f)<35||poldegree(gcd(f,deriv(f)))>0,return(-1));
  my(key=[p,lift(f)],ans);
  if(mapisdefined(cache,key,&ans),return(ans));
  my(total=hyperellcharpoly(f),old=hyperellcharpoly(Mod(1,p)*D));
  ck(total%old==0,"missing old polynomial");
  ans=valuation(total/old,x^2-ellap(E,p)*x+p);mapput(cache,key,ans);ans
};
screen(e,nmax)={
  my(pp=[5,7,11,13,17,19,23,29,31,37,41,43,47],h=vector(#pp),left=List());
  for(a=1,nmax,for(b=1,nmax,
    my(m=cmap(a,b,e),n=m[1],q=m[2],w=deriv(n)*q-n*deriv(q));
    ck(poldegree(n)==3 && gcd(n,q)==1 && poldegree(w)==4 && poldisc(w)!=0,"cubic branching");
    my(j=1);while(j<=#pp && (e%pp[j]==0 || extra(n,q,pp[j])!=0),j++);
    if(j>#pp,listput(left,[a,b]),h[j]++)
  ));
  print("e=",e," (",nmax," by ",nmax,"), first rejections ",h,", remaining ",Vec(left));
  ck(#left==0,"no arithmetic exclusion for survivor")
};
screen(53,8);
screen(53*5*7*11*13,5);
{
  my(shapes=[[-1,-17,-7],[4726/3,-21173410/81,-7126808500/81],[1697/11,-28334/11,-213458/11]]);
  my(roots=[[1+2*d,-3-d,3-2*d],[188-53*d,-70*(271-159*d)/9,3100/9+1175*d/3],[53+27*d,-(212+85*d)/11,-188+135*d]]);
  for(j=1,3,
    my(k=shapes[j][1],q=shapes[j][2],r=shapes[j][3],a=x^3+q*x,b=k*x^2+r);
    ck(a-alpha*b==prod(i=1,3,x-roots[j][i]),"three ordered roots");
    ck(poldegree(gcd(a,b))==0 && poldisc(deriv(a)*b-a*deriv(b))!=0,"odd cubic monodromy");
    if(j>1,
      ck(valuation(k,53)==0 && valuation(q,53)==0 && valuation(r,53)==0 && valuation(k*q-r,53)==1,"intrinsic denominator");
      ck(kronecker(lift(Mod(-q,53)),53)==[1,-1][j-1] && subst(x^6-33*x^4-33*x^2+1,x,Mod(-q/k^2,53))==[14,6][j-1],"junctions"));
    my(p0=0);forprime(p=5,61,if(denominator(k)%p && denominator(q)%p && denominator(r)%p && extra(a,b,p)==0,p0=p;break()));ck(p0,"odd cubic rank test");print("Odd chart ",j,": exact rank three at test prime ",p0)
  );
  my(m=cmap(1,1,53));ck(polisirreducible(Mod(1,5)*(m[1]^2-2*m[1]*m[2]-m[2]^2)),"second seed sextic");
}
{
  my(r=[-1,0,1],picks=[[1,2,3],[1,3,4],[2,3,5],[3,5,7]],eps=53);
  for(j=1,#picks,
    my(a=picks[j],f=prod(i=1,3,x-r[i]-eps*d*a[i]),g=prod(i=1,3,x-r[i]+eps*d*a[i]));
    my(n=subst(liftall((alpha*g-beta*f)/(2*d)),t,0),q=subst(liftall((g-f)/(2*d)),t,0));
    ck(n-alpha*q==f && n-beta*q==g && poldegree(gcd(n,q))==0 && poldisc(n'*q-n*q')!=0,"contracted center and labels");
    my(p0=0);forprime(p=5,47,if(extra(n,q,p)==0,p0=p;break()));ck(p0,"contracted center witness");
    print("Contracted center ",a,": exact rank three at test prime ",p0)
  )
}
