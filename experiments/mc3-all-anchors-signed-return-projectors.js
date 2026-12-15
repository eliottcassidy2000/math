const assert=require('node:assert/strict');
const gcd=(a,b)=>b?gcd(b,a%b):a;
const lcm=(a,b)=>a/gcd(a,b)*b;
function add(M,h,c){const x=(M.get(h)||0n)+c;if(x)M.set(h,x);else M.delete(h);}
function plus(A,B,s=1n){const M=new Map(A);for(const [h,c] of B)add(M,h,s*c);return M;}
const eq=(A,B)=>A.size===B.size&&[...A].every(([x,c])=>B.get(x)===c);
function sat(n,m){let g=gcd(n,m);while(true){const h=gcd(n,g*g);if(h===g)return g;g=h;}}
function Pi(a,S){let R=new Map;for(let [s,c] of S){let g=gcd(a,s);add(R,s/g,c*g);}return R;}
function lift(a,Y){let R=new Map;for(let [h,c] of Y){const g=sat(a,h);if(c%g)return null;add(R,h*g,c/g);}return R;}
function P(a,X){const R=new Map;for(let [s,c] of X){const k=sat(s,s/gcd(s,a));add(R,k,c*(s/k));}return R;}
function glue(as,ys){
 const L=as.map((a,i)=>lift(a,ys[i]));
 if(L.some(x=>x===null))return null;
 for(let i=0;i<as.length;i++)for(let j=0;j<i;j++){
   let b=lcm(as[i],as[j]);if(!eq(Pi(b/as[i],ys[i]),Pi(b/as[j],ys[j])))return null;
 }
 let X=new Map;as.forEach((a,i)=>{X=plus(plus(X,L[i]),P(a,X),-1n);});
 return X;
}
let basis=0,tests=0;
for(let a=1n;a<=15n;a++)for(let b=1n;b<=15n;b++)for(let s=1n;s<=40n;s++){
 const U=new Map([[s,1n]]);
 assert(eq(P(a,P(b,U)),P(lcm(a,b),U)));
 assert(eq(P(a,U),lift(a,Pi(a,U))));basis++;
}
for(let a=2n;a<=10n;a++)for(let b=2n;b<=10n;b++)for(let c=2n;c<=10n;c++){
 for(let j=0n;j<5n;j++){
   const X=new Map();for(let s=1n;s<=20n;s++)add(X,s,((a*s*s+b*s+c+j)%11n)-5n);
   const as=[a,b,c],ys=as.map(x=>Pi(x,X)),z=glue(as,ys);
   assert(z&&as.every((x,i)=>eq(Pi(x,z),ys[i])));tests++;
 }
}
assert(glue([2n,4n],[new Map([[1n,1n]]),new Map([[1n,2n]])])===null);
console.log({basis,tests});
