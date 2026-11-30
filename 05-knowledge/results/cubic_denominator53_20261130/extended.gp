\\ Run gp -s 192M -fq extended.gp.
require(ok,msg)=if(!ok,error(msg));
D=x^12-33*x^8-33*x^4+1; qual=x^2-2*x-1;
small(e,h)={
  my(L=List());for(i=0,(2*h+1)^(e+1)-1,
    my(ds=digits(i,2*h+1),v=vector(e+1,j,-h));for(j=1,#ds,v[e+1-#ds+j]+=ds[j]);
    my(f=Pol(v));if(f && pollead(f)>0 && gcd(v)==1,listput(L,f)));
  Vec(L)
};
linearprod(e)={my(L=List());for(a=0,e,for(b=0,e-a,for(c=0,e-a-b,listput(L,x^a*(x-1)^b*(x+1)^c))));Vec(L)};
exc(n,q)={
  my(j=deriv(n)*q-n*deriv(q));j/=gcd(j,deriv(j));j/=gcd(j,q);
  my(v=polresultant(j,n-y*q,x));if(!poldegree(v),return([]));
  my(H=gcd(v,subst(v,y,-y)));if(poldegree(H)<2,return([]));
  my(F=factor(H)[,1],ans=List());for(i=1,#F,my(f=F[i]);if(poldegree(f)!=2||polcoef(f,1)!=0,next);
    my(c=-polcoef(f,0)/polcoef(f,2),u);if(c>0 && ispower(6912/c,4,&u),listput(ans,u)));
  Vec(ans)
};
ram(n,q,h)={my(f=factor(h^4*n^2-6912*q^2));sum(i=1,matsize(f)[1],(f[i,2]%2)*poldegree(f[i,1]))};
run(m)={
  my(lookupA=[-36*x^2,-3*(x^4-6*x^2+1),-3*(x^4+6*x^2+1)]);
  my(lookupB=[-6*(x^4-6*x^2+1),18*(x^2-1)^2,12*(x^4+1)]);
  my(witness=[x,x^2-1,x^2+1]);
  my(S=[1,qual,x^4+1,x^4+6*x^2+1,qual*(x^4+1),qual*(x^4+6*x^2+1)]);
  for(j=1,#S,my(d=S[j],e=poldegree(d),da=(m/3-e)/2,db=(m-12+e)/2);
    if(da<0 || (m==12 && !e),next);
    my(as=if(m==12,small(da,7),linearprod(da)),bs=if(m==12,small(db,7),linearprod(db)),count=0,hits=0);
    for(i=1,#as,for(k=1,#bs,
      my(a=as[i],b=bs[k],n=(D/d)*b^2,q=d^3*a^6);
      if(max(poldegree(n),poldegree(q))!=m || poldegree(gcd(n,q))!=0,next);
      count++;my(ex=exc(n,q));for(jj=1,#ex,my(h=ex[jj],r=ram(n,q,h));hits++;
        require(m==12 && (j==3 || j==4) && a==1 && r==8,"unexpected exception shape");
        my(loc=select(k->witness[k]==b,[1,2,3]));require(#loc==1,"numerator control");
        my(x0=if(j==3,lookupA,lookupB)[loc[1]]/d);
        require(x0^3-36*x0==h^2*n/q,"reducible control");print([m,j,a,b,h,r]));
    ));my(expected=if(m==12,[[0,0],[5112,0],[1441,3],[1441,3]],[[92,0],[90,0],[84,0],[84,0],[84,0],[84,0]]));
    require([count,hits]==expected[j],"box census");print("DONE ",[m,j,count,hits])
  );
};
run(12)
run(18)
