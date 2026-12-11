const assert=require("node:assert/strict");
const length=x=>x.toString(2).length;
function rev(x,m){let y=0n;for(let j=0;j<m;j++){y=(y<<1n)|(x&1n);x>>=1n;}return y;}
function D(q){let d=1n;while(q){const b=q&1n;q>>=1n;if(b)d-=q+(q&1n);}return d;}
function G(u){let g=1n;while(u){const b=u&1n;u>>=1n;if(!b)g+=u+(u&1n);}return g;}
let checked=0;
for(let k=1;k<=5;k++){
 const l=4**k, L=1n<<BigInt(l), m=2*l+5,M=1n<<BigInt(m),lambda=M-1n;
 let K, prev;
 const rows=[];
 for(let mask=0;mask<(1<<k);mask++){
   let z=1n;
   for(let j=0;j<k;j++){
     const d=4**j;
     let f=0n;
     for(const r of (mask>>j&1?[0,2,3]:[0,1,3]))f|=1n<<BigInt(r*d);
     z*=f;
   }
   const Q=rev(z,l);
   if(K===undefined)K=z*Q;
   assert.equal(z*Q,K);
   assert.equal(length(z),l);assert.equal(length(lambda*Q),m+l);assert.equal(length(z-1n),l);
   const rhoNumerator=rev(lambda*Q,m+l);
   assert.equal(2n*M*rhoNumerator,(M-1n)*(3n*L-2n*z)*M);
   const J=L*lambda*K,A=2n*J-lambda*K,B=2n*J+K,U=(2n*L-1n)*z-1n;
   rows.push([Q,2n*A+D(lambda*Q)+G(U)-1n,A,B,J]);
 }
 rows.sort((x,y)=>x[0]<y[0]?-1:1);
 for(const row of rows){
   if(prev){assert(row[1]<prev[1]);assert.deepEqual(row.slice(2),prev.slice(2));}
   prev=row;checked++;
 }
}
console.log({checked});
