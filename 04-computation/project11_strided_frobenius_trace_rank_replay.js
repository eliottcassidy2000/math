const assert=(v,m)=>{if(!v)throw Error(m)};
const mul=(a,b)=>{let z=0;while(b){if(b&1)z^=a;b>>=1;a<<=1;if(a&64)a^=67;}return z;};
const pow=(a,n)=>{let b=1;while(n){if(n&1)b=mul(b,a);n>>=1;a=mul(a,a);}return b;};
for(let i=1;i<64;i++)assert(pow(i,63)===1,"field");
function rref(A,n){A=A.map(x=>x.slice());let k=0, piv=[];for(let j=0;j<n&&k<A.length;j++){let l=k;while(l<A.length&&!A[l][j])l++;if(l===A.length)continue;[A[k],A[l]]=[A[l],A[k]];A[k]=A[k].map(x=>mul(x,pow(A[k][j],62)));for(let i=0;i<A.length;i++)if(i!==k){let m=A[i][j];if(m)A[i]=A[i].map((x,t)=>x^mul(m,A[k][t]));}piv.push(j);k++;}return [A.slice(0,k),piv];}
function ker(A,n){const [B,p]=rref(A,n),z=[];for(let j=0;j<n;j++)if(!p.includes(j)){const v=Array(n).fill(0);v[j]=1;p.forEach((x,i)=>v[x]=B[i][j]);z.push(v);}return z;}
function profile(b,g){const r=b.length,W=Array.from({length:6/g},(_,j)=>b.map(x=>pow(x,2**(g*j)))),s=rref(W,r)[0].length;
const R=ker(W,r),all=[];for(let j=0;j<g;j++)for(const c of R)all.push(c.map(x=>pow(x,2**j)));const d=rref(all,r)[0].length;
let brute=0;for(let mask=0;mask<1<<r;mask++){const x=b.map((_,i)=>(mask>>i)&1);if(rref([...W,x],r)[0].length===s)brute++;}
assert(brute===2**(r-d),"dimension");assert(Math.ceil(g*(r-s)/(g-1))<=d&&d<=Math.min(r,g*(r-s)),"bound");return [r,s,d,r-d];}
const a=Array.from({length:64},(_,i)=>i).find(x=>x>1&&pow(x,8)===x),beta=Array.from({length:64},(_,i)=>i).find(x=>pow(x,8)!==x);
const p=[profile([1,a,beta],3),profile([1,beta,a^mul(pow(a,2),beta)],3)];assert(JSON.stringify(p)==="[[3,2,2,1],[3,2,3,0]]","examples");
let n=0;for(let a=1;a<64;a++)for(let b=1;b<64;b++)for(let c=1;c<12;c++){if(a===b||a===c||b===c||(a^b)===c)continue;profile([a,b,c],2);profile([a,b,c],3);n+=2;}console.log({n,a,beta,p});
