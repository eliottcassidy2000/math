// node replay.js

const ck=(v,s)=>{if(!v)throw Error(s);};
const g=(a,b)=>b?g(b,a%b):a;
const G=(a,b)=>a>0n&&b>0n?g(a,b):g(a<0n?-a:a,b<0n?-b:b);
function sqr(n){if(n<0n)return null;if(n<2n)return n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));
 for(;;){let y=(x+n/x)/2n;if(y>=x)return x*x===n?x:null;x=y;}}
function data(r){let X=r*r*(r*r-1n)/12n,d=1n,W=1n;
 for(let p=2n;p*p<=X;p++){let a=0;while(X%p===0n){a++;X/=p;}if(a&1)d*=p;W*=p**BigInt(a>>1);}
 return [d*X,W];}
function divisors(W){let a=[];for(let x=1n;x*x<=W;x++)if(W%x===0n){a.push(x);if(W/x!==x)a.push(W/x);}return a;}
function get(r,P,V){
 let L=sqr(r*r+4n*P);if(L===null||L<=r||(L-r)%2n)return null;
 let p=(L+r)/2n,q=(L-r)/2n, start=2n*(P+V)-r*(L-1n);
 return start>0n?{r,p,q,P,V,L,start,den:2n*r}:null;
}
function knotInverse(r){
 const [d,w]=data(r),DW=d*w,out=[];
 for(const u of divisors(DW))for(const v of divisors(DW/u)){
  if(g(u,v)!==1n||u*u<=d*v*v)continue;
  const [P,V,W]=[u*u+d*v*v,u*u-d*v*v,2n*u*v],h=g(g(P,V),W);
  if(w%(W/h)!==0n)continue;const scale=w/(W/h);
  const b=get(r,scale*P/h,scale*V/h);if(b)out.push({...b,u,v,d,w});
 }
 return out;
}
function raw(r){const D=r*r*(r*r-1n)/12n,out=[];
 for(const a of divisors(D))if(a*a<=D&&(a+D/a)%2n===0n){
   const P=(a+D/a)/2n,V=(D/a-a)/2n,b=get(r,P,V);if(b)out.push(b);
 }
 return out;
}
for(let r=2n;r<=90n;r++){const a=knotInverse(r).map(x=>x.q).sort().join(),b=raw(r).map(x=>x.q).sort().join();ck(a===b,'conic inverse');}
function gauss(r,u,v){
 const [d,w]=data(r);if(d!==1n)return [];
 return gaussW(r,w,u,v);
}
function gaussW(r,w,u,v){
 const P0=u*u+v*v,a=u*u-v*v,b=2n*u*v,out=[];
 for(const [X,Y] of [[a,b],[b,a]])if(w%X===0n){
 const s=w/X,A=get(r,s*P0,s*Y);if(A)out.push(A);
 }
 return out;
}
for(const [u,v,q] of [[3n,2n,13n],[7n,6n,25n]]){
 const t=gauss(26n,u,v);ck(t.length===1&&t[0].q===q,'marked torus inverse');
 let found=[],r=1n,s=0n;
 for(let j=1;j<=512;j++){[r,s]=[2n*r+3n*s,r+2n*s];if(gaussW(r,r*s/2n,u,v).length)found.push(j);}
 ck(found.join()==='3','bounded Pell scan');
}
const N=78n,X=2028n,Y=91260n;
ck(Y*Y===X**3n-N*N*X,'ellipse');
const leg1=(X*X-N*N)/Y;
ck(leg1===45n&&2n*N*X*15n===52n*Y&&leg1*52n===2n*15n*N,'congruent triangle');
console.log('Exact conic inverses through r=90, both r=26 knots, and the finite Pell scan pass.');

