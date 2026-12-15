const assert=require('node:assert/strict');
const gcd=(x,y)=>y?gcd(y,x%y):x;
const add=(M,j,c)=>{if(c)M.set(j,(M.get(j)||0n)+c)};
const prod=(A,B)=>{let M=new Map();for(const [a,u] of A)for(const [b,v] of B){const g=gcd(a,b);add(M,a/g*b,g*u*v);}return M};
const power=(A,a)=>{let M=new Map();for(const [j,c] of A){const g=gcd(a,j);add(M,j/g,c*g);}return M};
const eq=(A,B)=>A.size===B.size && [...A].every(([j,c])=>B.get(j)===c);
function row(a,L){
  if(L%a!==0n)return 0n;
  let q=L/a,g=gcd(a,q);
  while(true){const j=gcd(a,g*g);if(j===g)return g;g=j;}
}
let checks=0;
for(let a=1n;a<=30n;a++)for(let L=1n;L<=80n;L++){
 const g=row(a,L),D=[];
 for(let s=1n;s<=L;s++){const d=gcd(a,s);if(a/d*s===L)D.push(d);}
 assert.equal(D.length?D.reduce(gcd):0n,g);
 if(g)assert(D.includes(g));
 checks++;
}
let certs=0;
for(const ws of [[3n,5n,7n],[3n,3n,5n,9n],[1n,3n,7n,11n,15n],[5n,9n,11n,17n]]){
 const W=ws.reduce((a,b)=>a+b,0n), a=ws.reduce((a,b)=>a*b,1n)*(2n*W+1n), A=new Map([[a,1n],[2n,1n]]);
 for(let T=0n;T<=W;T++){
  const Ya=new Map(),Yb=new Map(),B=new Map();
  add(Ya,1n,2n*(W-T));add(Ya,2n,T);
  add(B,a,2n*(W-T));add(B,2n*a,T);
  for(const w of ws){add(Yb,w,2n);add(B,2n*w,2n);}
  assert(eq(power(Ya,2n),power(Yb,a)));
  assert(eq(prod(power(A,a),Ya),power(B,a)));
  assert(eq(prod(power(A,2n),Yb),power(B,2n)));
  for(let mask=0;mask<2**ws.length;mask++){
   let X=new Map(),s=0n;
   for(let i=0;i<ws.length;i++){
      if(mask>>i&1){s+=ws[i];add(X,2n*ws[i],1n);}else add(X,ws[i],2n);
   }
   assert.equal(eq(prod(A,X),B),s===T);
   certs++;
  }
 }
}
console.log({checks,certs});
