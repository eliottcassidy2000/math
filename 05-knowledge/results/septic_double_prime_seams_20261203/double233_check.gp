\\ The central interval used in the last check is proved by double233_central.cpp.
check(b,s)=if(!b,print("Failed: ",s);quit(1));
t=466; c=t*(t-1); b=t*c;
E=ellminimalmodel(ellinit([1-c,-b,-b,0,0]));
A=ellminimalmodel(elltwist(E,5)); N=107759697557550;
check(A[1..5]==[1,1,0,-1128605085592161571500,14593555628915912669243196450000],"model");
check(ellglobalred(A)[1]==N && ellrootno(A)==1 && A.disc>0,"conductor, sign and real components");
check(ellglobalred(A)[3]==14 && ellap(A,7)==-1,"Tamagawa and ordinary reduction");
check(ellglobalred(E)[1]==N/5 && issquarefree(N/5) && N%25==0,"semistable conductor");
check(ellisomat(E,0,1)[2]==[1,7;7,1],"untwisted full rational isogeny class");
check(A.c4==25*E.c4 && A.c6==125*E.c6 && A.disc==5^6*E.disc,"minimal twist scaling");
atanlo(d)=sum(j=0,9,(-1)^j/((2*j+1)*d^(2*j+1)));
atanhi(d)=atanlo(d)+1/(21*d^21);
pis=[16*atanlo(5)-4*atanhi(239),16*atanhi(5)-4*atanlo(239)];
s=10^17; ss=sqrtint(N*s^2); tl=2*pis[1]*s/(ss+1); th=2*pis[2]*s/ss;
rlo=floor(s*sum(j=0,3,(-th)^j/j!)); rhi=ceil(s*sum(j=0,4,(-tl)^j/j!));
check([rlo,rhi]==[99999939472664646,99999939472664647],"r bounds used by C++");
\\ Find rational brackets for the cubic roots; certify each bracket by exact signs.
g=4*x^3+A.b2*x^2+2*A.b4*x+A.b6;
rootScale=10^6; rb=vector(3,i,floor(rootScale*polrootsreal(g)[i]));
for(i=1,3,check(subst(g,x,rb[i]/rootScale)*subst(g,x,(rb[i]+1)/rootScale)<0,"cubic sign bracket"));
check(rb[1]+1<rb[2] && rb[2]+1<rb[3],"distinct root brackets");
periodBounds()={
  my(s=10^12,m=rb[3]-rb[1],n=rb[3]-rb[2]);
  my(a=sqrtint((m-1)*s^2/rootScale),b=sqrtint((n-1)*s^2/rootScale));
  my(A=sqrtint((m+1)*s^2/rootScale)+1,B=sqrtint((n+1)*s^2/rootScale)+1);
  for(i=1,9,my(ab=sqrtint(a*b),AB=sqrtint(A*B)+1);
    a=floor((a+b)/2); b=ab; A=ceil((A+B)/2); B=AB);
  [pis[1]*s/A,pis[2]*s/b];
};
period=periodBounds();
check(64512-1/7<(5745117/10^6)/period[2] && (5745120/10^6)/period[1]<64512+1/7,"unique period quotient in Z/7");
check(64512/(2*14)==2304 && valuation(2304,7)==0,"seven-primary order");
print("Semistable two-curve isogeny class; closed winding denominator divides 7. The central interval singles out 64512.");
