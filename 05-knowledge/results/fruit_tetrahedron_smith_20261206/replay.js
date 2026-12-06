'use strict';
const ok=(b,m)=>{if(!b)throw Error(m);};
function gcd(a,b){return b?gcd(b,a%b):a<0n?-a:a;}
function F(n,d=1n){n=BigInt(n);d=BigInt(d);let g=gcd(n,d)*(d<0n?-1n:1n);return [n/g,d/g];}
const plus=([a,b],[c,d])=>F(a*d+c*b,b*d);
const neg=([a,b])=>[-a,b];
const sub=(a,b)=>plus(a,neg(b));
const mul=([a,b],[c,d])=>F(a*c,b*d);
const div=([a,b],[c,d])=>F(a*d,b*c);
const same=(a,b)=>a[0]===b[0]&&a[1]===b[1];
const add=x=>x.reduce(plus,F(0));
function dbl(x,y,u,v){
 let A=F(u+v), B=F(u*v);
 const f=xx=>mul(mul(xx,plus(xx,F(u))),plus(xx,F(v)));
 ok(same(mul(y,y),f(x)),'source on curve');
 let m=div(add([mul(F(3),mul(x,x)),mul(F(2),mul(A,x)),B]),mul(F(2),y));
 let X=sub(mul(m,m),plus(A,mul(F(2),x)));
 let Y=sub(mul(m,sub(x,X)),y);
 ok(same(mul(Y,Y),f(X)),'double on curve');
 return [X,Y];
}

const A=F(109),B=F(224);
function point(P,Q){
 if(!P)return Q;if(!Q)return P;const [x,y]=P,[u,v]=Q;
 if(same(x,u)&&same(y,neg(v)))return null;
 const m=same(x,u)?div(add([mul(F(3),mul(x,x)),mul(F(2),mul(A,x)),B]),mul(F(2),y)):div(sub(v,y),sub(u,x));
 const X=sub(mul(m,m),add([A,x,u])),Y=sub(mul(m,sub(x,X)),y);
 const f=mul(X,add([mul(X,X),mul(A,X),B]));
 ok(same(mul(Y,Y),f),'elliptic group point');
 return [X,Y];
}
const G=[F(-4),F(28)];let P=null;for(let i=0;i<9;i++)P=point(P,G);
const [X,Y]=P,D=mul(F(7),sub(F(4),X));
let r=[div(add([F(56),neg(X),Y]),mul(F(2),D)),
       div(add([F(56),neg(X),neg(Y)]),mul(F(2),D)),
       div(sub(F(-28),mul(F(6),X)),D)];
ok(same(add(r),F(1)),'normalized fruit sum');
let l=r.reduce((u,[,d])=>u/gcd(u,d)*d,1n);let ints=r.map(([a,d])=>a*(l/d));
ok(ints.every(n=>n>0n),'positive 9G');
ok(gcd(gcd(...ints.slice(0,2)),ints[2])===1n,'primitive fruit');
ok(ints.map(n=>n.toString().length).join()==='81,80,79','reported digit lengths');
function det3(q){
 return q[0].reduce((s,z,j)=>plus(s,mul(j===1?neg(z):z,
  sub(mul(q[1][(j===0?1:0)],q[2][j===2?1:2]),
      mul(q[1][j===2?1:2],q[2][(j===0?1:0)])))),F(0));
}
function trial(a,b,c,n){
 const s=a+b+c, x=F(b+c),y=F(c+a),z=F(a+b),w=F(-s,n+3n);
 const J=[a,b,c].map((p,i)=>div(F(p),[x,y,z][i]));const h=add(J);
 const tau=add([mul(mul(x,y),z),mul(mul(x,y),w),mul(mul(x,z),w),mul(mul(y,z),w)]);
 const q=[[plus(x,y),neg(y),F(0)],[neg(y),plus(y,z),neg(z)],[F(0),neg(z),plus(z,w)]];
 ok(same(det3(q),tau),'grounded C4 determinant');
 const gs=div(F(s),plus(h,F(3)));
 ok(same(div(tau,add([mul(x,y),mul(x,z),mul(y,z)])),plus(gs,w)),'Schur return');
 const pp=a*b+a*c+b*c,qq=a*b*c;
 ok(same(sub(h,F(n)),F(s**3n-(n+2n)*s*pp+(n+3n)*qq,(a+b)*(a+c)*(b+c))),'fruit numerator');
 return h;
}
ok(same(trial(...ints,4n),F(4)),'reproduced exact fruit score');
ok(same(trial(3n,2n,1n,4n),F(17,10)),'3–4–5 control');
ok(same(trial(1n,1n,3n,2n),F(2)),'isosceles control');
for(let a=1;a<=18;a++)for(let b=1;b<=18;b++)for(let c=1;c<=18;c++){
 let x=BigInt(a*a),y=BigInt(b*b),z=BigInt(c*c);
 ok((x+y+z)*(x*y+y*z+z*x)%(2n*x*y*z)!==0n,'complementary square obstruction control');
 if(gcd(gcd(BigInt(a),BigInt(b)),BigInt(c))===1n){
 const p=[x,y,z].filter(z=>z%3n!==0n).length;
 ok(p!==0,'primitive at 3');
 const s=x+y+z,P=x*y+y*z+z*x,Q=x*y*z;
 ok((s**3n-6n*s*P+7n*Q)%3n!==0n,'primal square obstruction mod 3');
 }
}
const c4=16n*(109n**2n-3n*224n);
const delta=16n*224n**2n*(109n**2n-4n*224n);
ok(delta===2n**14n*5n*7n**2n*13n**3n,'fruit discriminant');
for(const [p,u,v] of [[7n,39n,150n],[13n,51n,4851n]])
 ok(c4%p!==0n&&delta%p===0n&&u*v*(v-u)%p!==0n,'potential-good discrepancy');
console.log('PASS: positive 9G; exact C4 determinant and Schur complement; square screens; reduction mismatch.');
