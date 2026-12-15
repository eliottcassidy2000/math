const assert=require('node:assert/strict');
const fact=n=>{let a=1;while(n>0)a*=n--;return a};
const gcd=(a,b)=>b?gcd(b,a%b):a;
const lcm=(a,b)=>a*b/gcd(a,b);
const der=n=>{let a=0;for(let k=0;k<=n;k++)a+=(-1)**k*fact(n)/fact(k);return a};
const fall=(x,k)=>{let a=1;for(let j=0;j<k;j++)a*=x-j;return a};
const rows=[];
for(let n=2;n<=12;n++){
 const L=n*fact(n-2);
 for(let x=0;x<=n;x++)if(x!==n-1){
   let A=0;for(let k=0;k<=n-2;k++)A+=(-1)**k*L/fact(k)*fall(x,k);
   A+=(-1)**(n-1)*fall(x,n);
   assert.equal(A,x?0:L);
 }
 function branchCycles(left,lo,ss){
   if(!left){
     let d=1;for(const s of ss)d=lcm(d,s);
     assert.equal(L%(2*d),0,[n,ss]);return;
   }
   for(let x=lo;x<=left;x++)branchCycles(left-x,x,[...ss,x]);
 }
 branchCycles(n-2,2,[]);
 rows.push([n,der(n),fact(n)/gcd(der(n),fact(n)),L]);
}
assert.deepEqual(rows.slice(0,6),[[2,1,2,2],[3,2,3,3],[4,9,8,8],[5,44,30,30],[6,265,144,144],[7,1854,280,840]]);
console.log(rows);