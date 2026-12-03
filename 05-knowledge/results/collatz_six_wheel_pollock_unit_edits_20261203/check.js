const ck=(x,s)=>{if(!x)throw Error(s)};
const F=j=>(j**3-j)/6,O=j=>(2*j**3+j)/3,sum=(A,f)=>A.reduce((s,j)=>s+f(j),0);
const prime=x=>{for(let d=2;d*d<=x;d++)if(x%d===0)return false;return x>=2};
function gcd(a,b){while(b)[a,b]=[b,a%b];return a;}
let arr=[];
for(let m=2;m*m+1<=313;m++)for(let n=1;n<m&&m*m+n*n<=313;n++){
 if((m-n)%2&&gcd(m,n)===1) {
  const t=[m*m-n*n,2*m*n,m*m+n*n];
  if(t.every(k=>prime(6*k-1)&&prime(6*k+1)))arr.push(t);
 }
}
ck(JSON.stringify(arr)==="[[25,312,313]]","least prime wheel triple");
for(const [a,b,c,z,w] of [[3,4,5,7800,31271],[25,312,313,2197846300,8791389099]]){
  const U=[6*a-1,6*b-1,6*c+1],V=[6*a+1,6*b+1,6*c-1];
  ck(sum(U,F)===z&&sum(V,F)===z&&sum(U,O)===w&&sum(V,O)===w+2,"Pythagorean two-unit edit");
}
for(let d=1;d<=1000;d++)for(const e of [-1,1])ck((3*(4*d+e)-e)===2*(6*d+e)&&(3*(8*d+e)+e)===4*(6*d+e),"bridge");
for(let u=2;u<=50;u++){const A=[2*u*u-u-1,2*u*u+u-1],B=[2*u*u-1,2*u*u];ck(sum(A,F)===sum(B,F)&&sum(A,O)+1===sum(B,O),"unit edit");}
console.log("Shallow Collatz bridges and both Pollock transfers: PASS");
