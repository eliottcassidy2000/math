
function cv(a){let z=0;for(let i=0;i<a.length;){if(!a[i]){i++;continue;}let j=i+1;while(a[j])j++;z+=Math.ceil((j-i)/2);i=j;}return z;}
function F(p,T){let a=Array(T).fill(0).concat(p,Array(T).fill(0)),c=0;for(let i=0;i<T;i++){c+=cv(a);a=a.slice(1).map((x,j)=>x^a[j]);}return c}
function v2(A){let v=0;while(A){let par=0,t=A;while(t){par^=1;t&=t-1}if(par)return v;let B=0;for(let i=30;i>0;i--)if(A&(1<<i)){A^= (1<<i)|(1<<(i-1));B^=1<<(i-1);}if(A)throw Error("not divisible");A=B;v++;}throw Error("zero");}

function d(a){const b=Array(a.length+1).fill(0);for(let i=0;i<a.length;i++){b[i]^=a[i];b[i+1]^=a[i];}return b;}
function rows(a,H){const x=[];for(let i=0;i<H;i++){x.push(a);a=d(a);}return x;}
function pop(a){let b=0;while(a){b++;a&=a-1;}return b;}
function sums(n){if(!n)return [0n,0n];const k=Math.floor(n/2),[W,R]=sums(k),b=(n&1)?2n**BigInt(pop(k)):0n;return [3n*W+b,W+R+b];}
function many(seed,T){
 return rows(seed,T).map(u=>{
  while(u.length<2*T)u=u.concat(0);
  const L=u.slice(0,T),R=u.slice(T),V=L.map((x,i)=>x^R[i]);
  const p=cv(u),A=cv(L.concat(V,V,R))-cv(L.concat(V,R)),B=cv(L.concat(V,R))-2*A;
  return [BigInt(p),BigInt(A),BigInt(B)];
 });
}
function fast(H,T,M){
 const Q=Math.floor(H/T),r=H%T,n=Math.floor(Q/2),[W,R]=sums(n),[E]=sums(Math.ceil(Q/2));
 let z=0n;
 for(let j=0;j<T;j++){const [p,a,b]=M[j];z+=p*E+2n*a*W+b*R;if(j<r)z+=(Q&1)?2n*a*(2n**BigInt(pop(n)))+b*(2n**BigInt(pop(n)-runExp(n))):p*(2n**BigInt(pop(n)));}
 return z;
}
function runExp(n){let j=0;while(n&1){n>>=1;j++;}return j;}
const counts={a:0,b:0,c:0};
for(let mask=1;mask<256;mask++){
 const A=Array.from({length:8},(_,i)=>(mask>>i)&1);while(!A.at(-1))A.pop();
 const v=v2(mask),T=2**Math.max(1,Math.ceil(Math.log2(A.length))),M=many(A,T);
 for(let j=0;j<4*T;j++){
  const x=rows(A,j+1).at(-1);let y=[1];for(let i=0;i<j+v;i++)y=d(y);if(cv(x)<cv(y))throw [mask,j];counts.a++;
 }
 for(const H of [0,1,T-1,T,T+1,2*T-1,2*T,2*T+1,3*T+1,4*T+3]){if(fast(H,T,M)!==BigInt(F(A,H)))throw [mask,H,fast(H,T,M),F(A,H)];counts.b++;}
 const x=F(A,2*T),y=F(A,4*T),base=2*3**Math.log2(T);
 const pure=rows([1],v+1).at(-1).join("");let a=A.slice();while(a[0]===0)a.shift();if((y-x===2*base)!==(a.join("")===pure))throw [mask,v,x,y,base];counts.c++;
}
console.log(counts);
