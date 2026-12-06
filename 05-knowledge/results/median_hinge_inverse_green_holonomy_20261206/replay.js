'use strict';
const sub=(v,w)=>v.map((a,i)=>a-w[i]),add=(v,w)=>v.map((a,i)=>a+w[i]),sc=(v,s)=>v.map(a=>s*a);
const J=([a,b])=>[-b,a],dot=(v,w)=>v.reduce((z,a,i)=>z+a*w[i],0),n2=a=>dot(a,a);
const ok=(a,s)=>{if(!a)throw Error(s)},close=(a,b)=>ok(Math.abs(a-b)<1e-8,'expected '+b+', got '+a);
function obs(C,P){
 return C.map((_,i)=>{
  const X=C[(i+1)%3],Y=C[(i+2)%3],M=sc(add(X,Y),.5);
  const A=J(sub(X,M)),B=sc(J(sub(Y,M)),-1);
  const G=J(sub(P,M)),H=sc(G,-1);
  A.forEach((v,i)=>close(B[i],v));
  return n2(sub(A,G))+n2(sub(A,H))+n2(sub(G,H));
 });
}
function inv(C,Q){
 const m=Q.reduce((a,b)=>a+b)/3;
 const S=C.map((v,i)=>(Q[i]-m)/6);
 const [a,b,c]=C.reduce(([a,b,c],[x,y])=>[a+x*x,b+x*y,c+y*y],[0,0,0]);
 const [u,v]=C.reduce((z,r,i)=>add(z,sc(r,S[i])),[0,0]);
 return [(c*u-b*v)/(a*c-b*b),(a*v-b*u)/(a*c-b*b)];
}
for(let s=1;s<=30;s++){
 const X=[[s+1,0],[0,2+s%3],[0,0]],G=sc(X.reduce(add,[0,0]),1/3);
 const C=X.map(v=>sub(v,G)),p=[s/6,-.1],Q=obs(C,p),pg=inv(C,Q),B=obs(C,[0,0]);
 Q.forEach((q,i)=>close(q-B[i],6*n2(p)+6*dot(p,C[i])));
 pg.forEach((u,i)=>close(u,p[i]));
 close(Q.reduce((a,b)=>a+b)/3,B[0]+6*n2(p));
}
const a=[1,1.3,2.4].map(l=>.5/Math.tanh(.5*l)),b=[1,1.3,2.4].map(l=>.5/Math.sinh(.5*l));
const A=a.map((v,i)=>v+a[(i+2)%3]);
function mat(sign){return [[A[0],-b[0],-sign*b[2]],[-b[0],A[1],-b[1]],[-sign*b[2],-b[1],A[2]]];}
function det([[a,b,c],[d,e,f],[g,h,i]]){return a*(e*i-f*h)-b*(d*i-f*g)+c*(d*h-e*g);}
const trace2=m=>m.flat().reduce((z,a)=>z+a*a,0);
close(trace2(mat(1)),trace2(mat(-1)));
close(det(mat(1))-det(mat(-1)),-4*b[0]*b[1]*b[2]);
console.log('Quarter-turn gluing, offset inversion, paraboloid condition, and unequal-edge holonomy checked.');
