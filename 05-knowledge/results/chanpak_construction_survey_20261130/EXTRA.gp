\\ Coefficients in midpoint coordinates x*u, y*u, x*v, y*v.
coefficients=[[9,12,9,16],[71,102,75,128],[117,166,85,128],[293,350,305,356]];
E61=2^60*(2^61-1);
factors61=[\
[[2, 2; 11, 1; 599, 1; 2543, 1; 6659, 1; 8369, 1; 117192583, 1; 2156115294019, 1; 1834042325365517, 1; 8165805737157120805937, 1], [2, 2; 359, 1; 336541506919151, 1; 29247979618812050133533274384466089111475051507982573537, 1]],\
[[2, 1; 3, 1; 31, 1; 37534241, 1; 19474291568171472740676569, 1; 103964889422215443929951832442875695027, 1], [2, 1; 3, 1; 2266297051, 1; 12538917119, 1; 82901202580739533558746587608182758434433874078235553, 1]],\
[[2, 1; 812701, 1; 1911109, 1; 8191655215323649333222879, 1; 555483334875387930177094479812514751, 1], [2, 1; 3, 3; 577, 1; 1144501288437769, 1; 6335321371784017, 1; 62565430501605390748531857861358889371, 1]],\
[[2, 1; 5, 1; 16957326808737209, 1; 83354980874368569304819945727201956276138429941644645303, 1], [2, 1; 3, 3; 5, 3; 2094040965663270314726876396891294306846369354254230567645995645249461, 1]]];

cone(p,b,R,s,M,g,d,x,y)={
  if(x<=0 || y<0,return([]));
  my(u=(x*(M-R*g)-s*y*g)/d, v=(g+2*y*u)/x);
  if(denominator(u)!=1 || denominator(v)!=1 || u<=0 || v<0,return([]));
  if(p*x*u+b*y*u+R*x*v+s*y*v!=M || x*v-2*y*u!=g,error("physical readout mismatch"));
  [x,x+y,u,u+v]
}

port_parity(h,q)=(h%2 && (q%2==0 || [h,q]==[1,1]));
port_order(h,q)={
  my(n=min(2*q\h-1,logint(q,2)+1));
  n>=1 && min(n,logint(h,2)+1)! >= h
}

extra_inverse(index,M,g,fac,verbose=0)={
  my(cf=coefficients[index],p=cf[1],b=cf[2],R=cf[3],s=cf[4],B=b+2*R,Z=M-R*g);
  my(N=2*Z^2+B*Z*g+p*s, disc=B^2-8*p*s, form=Qfb(p,B,2*s));
  if(abs(g)!=1 || factorback(fac)!=N,error("target norm mismatch"));
  for(i=1,matsize(fac)[1],if(!isprime(fac[i,1]),error("factor not proved prime")));
  my(A,Ainv,candidates=List(),counts=[0,0,0,0],divs=divisors(fac,1));
  if(disc>0,
    if(disc%4,error("expected integral square-root basis"));
    my(e=quadunit(disc));if(norm(e)==-1,e=e^2);
    my(t=2*component(e,2),w=component(e,3));
    A=[(t-B*w)/2,-2*s*w;p*w,(t+B*w)/2];Ainv=A^-1;
    if(matdet(A)!=1 || t^2-disc*w^2!=4 || w<=0,error("Pell generator"))
  );
  for(i=1,#divs,
    my(d=divs[i][1]);if(d%2==0,next);
    my(reps=qfbsolve(form,divs[i],1));
    for(j=1,#reps,
      my(k=reps[j]~,row);
      if(disc<0,
        forstep(sgn=-1,1,2,
          row=cone(p,b,R,s,M,g,d,sgn*k[1],sgn*k[2]);
          if(#row,listput(candidates,row))
        ),
        if(2*p*k[1]+B*k[2]<0,k=-k);
        while(k[2]<0,k=A*k);
        while((Ainv*k)[2]>=0,k=Ainv*k);
        while(k[1]>0,
          if(p*k[1]^2+B*k[1]*k[2]+2*s*k[2]^2!=d,error("orbit"));
          row=cone(p,b,R,s,M,g,d,k[1],k[2]);
          if(#row,listput(candidates,row));k=A*k
        )
      )
    )
  );
  my(rows=Set(Vec(candidates)),viable=List());
  for(i=1,#rows,my(h=rows[i][1],q=rows[i][2],u=rows[i][3],r=rows[i][4]);
    counts[1]++;
    if(!port_parity(h,q) || !port_parity(u,r),next);counts[2]++;
    if((h*q*u*r)%3==0,next);counts[3]++;
    if(!port_order(h,q) || !port_order(u,r),next);counts[4]++;
    listput(viable,rows[i])
  );
  if(verbose,print("index ",index," sign ",g," norm divisors ",#divs," counts ",counts));
  [counts,Vec(viable)]
}

{
  for(i=1,4,forstep(g=-1,1,2,
    my(result=extra_inverse(i,E61,g,factors61[i][(g+3)/2],1));
    my(expected=if(i==1 && g==-1,[22,12,4,0],[0,0,0,0]));
    if(result[1]!=expected,error("unexpected census"))
  ));
  for(i=1,4,forstep(g=-1,1,2,
    my(cf=coefficients[i],p=cf[1],b=cf[2],R=cf[3],s=cf[4],B=b+2*R);
    my(hit=if(g==1,[1,1,1,2],[91,628,5,64]));
    my(x=hit[1],y=hit[2]-x,u=hit[3],v=hit[4]-u);
    my(M=p*x*u+b*y*u+R*x*v+s*y*v,Z=M-R*g);
    my(result=extra_inverse(i,M,g,factor(2*Z^2+B*Z*g+p*s)));
    if(!setsearch(Set(result[2]),hit),error("known physical profile missing"))
  ));
  print("All eight physical controls recovered.")
}
