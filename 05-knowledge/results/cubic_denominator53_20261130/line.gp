\\ Run gp -fq line.gp.
insist(ok,msg)=if(!ok,error(msg));
F(z)=z^3-36*z;
D=t^12-33*t^8-33*t^4+1;s=t^2+t^(-2);L=1/53;
insist(D/t^6==F(s),"seed squareclass identity");
crit=48^2*3;
insist(poldisc(F(x)-y,x)==-27*(y^2-crit),"two finite critical values");
f=L^4*D^2-crit*t^12;
insist(poldegree(f,t)==24 && poldegree(gcd(f,deriv(f,t)),t)==0,"24 simple branch values");
insist(poldegree(gcd(f,D),t)==0 && poldegree(D)==12 && poldegree(gcd(D,deriv(D,t)),t)==0,"36 simple marked branches upstairs");
d=Mod(t,t^2-2);
insist((d-1)^2+(d-1)^(-2)==6 && (-d-1)^2+(-d-1)^(-2)==6,"two marked fibers");
insist(F(x)==x*(x-6)*(x+6),"separate torsion labels");
print("lambda=1/53; branch count 24; cubic base genus ",(24-6+2)/2,", double cover genus ",2*10-1+36/2,"; degree 12 and trace zero.");
