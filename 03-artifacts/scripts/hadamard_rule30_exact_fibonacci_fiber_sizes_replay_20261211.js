const max=10, F=[0,1];for(let i=2;i<=max+2;i++)F[i]=F[i-1]+F[i-2];
const K=Array.from({length:max+1},()=>new Map()),S=Array.from({length:max+1},()=>new Map());
const add=(M,k,x)=>{const y=(M.get(k)||0)+x;if(y)M.set(k,y);else M.delete(k);};
[1,-2,1,-2,-2].forEach((a,j)=>add(K[j],1,a));
for(let r=2;r<=max;r++)for(const [j,b] of [[0,1],[1,-1],[3,2]])if(r+j<=max)add(K[r+j],F[r+1],-b);
let checked=0,unit=[];
for(let n=1;n<=max;n++){
 for(const [u,q] of K[n])add(S[n],u,-n*q);
 for(let j=1;j<n;j++)for(const [u,q] of K[j])for(const [v,r] of S[n-j])add(S[n],u*v,-q*r);
 const target=new Map(S[n]);add(target,F[n-1]+F[n+1],1);
 unit.push(target.get(1)||0);
 const N=3**n, C=new Uint32Array(N),P=Array.from({length:n},(_,i)=>3**i);
 for(let b=0;b<N;b++){
   let z=0,x=b;const I=x%3===2;let t=x%3;
   for(let i=0;i<n;i++){x=Math.floor(x/3);const q=i===n-1?I:x%3===2;const r=(t!==0)^q;z+=(r?2:+(t===2))*P[i];t=x%3;}
   C[z]++;
 }
 const got=new Map();for(const f of C)if(f)add(got,f,1);
 if(got.size!==target.size||[...got].some(([x,y])=>target.get(x)!==y))throw Error([n,[...got],[...target]]);
 checked+=N;
}
console.log({checked,unit});
