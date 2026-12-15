function run() {
let panels=0, tests=0;
function rank(xs){const piv=[];for(let x of xs)while(x){let i=31-Math.clz32(x);if(piv[i])x^=piv[i];else {piv[i]=x;break;}}return piv.filter(Boolean).length;}
for(const [e,f] of [[2,7],[3,11],[4,19],[5,37]]){
 const q=1<<e, mul=(a,b)=>{let z=0;while(b){if(b&1) z^=a;b>>=1;a<<=1;if(a&q)a^=f;}return z;};
 const sq=a=>mul(a,a), pack=xs=>xs.reduce((z,a,i)=>z|(a<<(e*i)),0);
 for(let a=0;a<q;a++)for(let b=0;b<q;b++) for(let c=0;c<q;c++){
 const x=[a,b,c]; if(!pack(x))continue; panels++;
 const r=rank(x); let y=x, B=[], D=[];
 for(let j=1;j<=r;j++){
   for(let k=0;k<e;k++){const z=y.map(u=>mul(u,1<<k));B.push(pack(z));D.push(pack(z.map(u=>sq(u)^u)));}
   const dim=rank(B)-rank(D);
   if(rank(B)!==j*e||dim!==(j===r?r:0))throw Error([e,x,j,dim]);
   y=y.map(sq);tests++;
 }
 }
} return {panels,tests};}
console.log(run());
