const assert=require("node:assert/strict");
function run(L,t){
 const n=2**L,Q=2**t,M=Q-1,d=5, zero=()=>Array(d).fill(0), one=[1,0,0,0,0],z=[0,1,0,0,0];
 function add(a,b){return a.map((x,i)=>(x+b[i])&M);}
 function sub(a,b){return a.map((x,i)=>(x-b[i])&M);}
 function scale(a,b){return a.map(x=>(x*b)&M);}
 function mul(a,b){const c=Array(2*d-1).fill(0);for(let i=0;i<d;i++)for(let j=0;j<d;j++)c[i+j]=(c[i+j]+a[i]*b[j])&M;
 for(let j=2*d-2;j>=d;j--){c[j-d]=(c[j-d]+c[j])&M;c[j-d+2]=(c[j-d+2]+c[j])&M;}
 return c.slice(0,d);}
 const two=scale(one,2), table=Array.from({length:32},(_,n)=>one.map((_,i)=>n>>i&1));
 const plain=a=>a.reduce((x,b,i)=>x+((b&1)<<i),0);
 function inv(a){let r=table.find(b=>plain(mul(a,b))===1);if(!r)throw Error("nonunit");
  for(let k=1;k<t;k*=2)r=mul(r,sub(two,mul(a,r)));return r;}
 function pow(x,n){let y=1n;x=BigInt(x);let w=BigInt(M);for(;n;n>>=1){if(n&1)y=y*x&w;x=x*x&w;}return Number(y);}
 function smith(c){const mat=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>c[(i-j+n)%n].slice()));
  let k=0,out=[];
  for(let v=0;v<t;v++){
   let count=0;
   while(k<n){
    let a=-1,b=-1;for(let x=k;x<n&&a<0;x++)for(let y=k;y<n;y++)if(plain(mat[x][y])){a=x;b=y;break;}
    if(a<0)break;
    [mat[a],mat[k]]=[mat[k],mat[a]];
    if(b!==k)for(const row of mat)[row[b],row[k]]=[row[k],row[b]];
    const J=inv(mat[k][k]);
    for(let i=k+1;i<n;i++)if(mat[i][k].some(Boolean)){const m=mul(J,mat[i][k]);for(let j=k+1;j<n;j++)mat[i][j]=sub(mat[i][j],mul(m,mat[k][j]));}
    k++;count++;
   }
   out.push(count);
   for(let i=k;i<n;i++)for(let j=k;j<n;j++)mat[i][j]=mat[i][j].map(x=>x>>1);
  }return out;
 }
 const c=Array.from({length:n},()=>scale(one,-2));let pj=one;
 for(let j=1;j<=L;j++){pj=mul(pj,z);for(let i=0;i<n;i+=2**j){c[i]=add(c[i],scale(pj,2**(j-1)));c[(i+1)%n]=sub(c[(i+1)%n],scale(pj,5*2**(j-1)));}}
 const s=[...Array(L+2)].map(zero),iz=[one];for(let j=1;j<=L;j++)iz.push(mul(iz.at(-1),z));
 for(let j=L;j>=0;j--)s[j]=add(s[j+1],iz[j]);
 const a=s.map((u,i)=>i===L+1?zero():inv(u));
 const us=a.slice(0,L+1).map((v,j)=>mul(sub(v,a[j+1]),inv(scale(one,Number((1n-5n**BigInt(2**j))/BigInt(2**(j+2)) % BigInt(Q))))));
 const B=Array.from({length:n},(_,i)=>us.reduce((x,u,j)=>add(x,scale(u,pow(5,i%2**j))),zero()));
 for(let i=0;i<n;i++){let total=zero();for(let j=0;j<n;j++)total=add(total,mul(c[j],B[(i-j+n)%n]));assert.deepEqual(total,scale(one,i===0?2**(2*L+1):0));}
 return [smith(c),smith(B)];
}
for(let L=1;L<=7;L++){const [c,b]=run(L,2*L+2);assert.equal(c.at(-1),1);assert.equal(c.at(-2),0);assert.equal(c.at(-3),0);assert.equal(c.at(-4),1);console.log([L,c,b]);}
