
const C=(n,k)=>{if(k<0||k>n)return 0;let a=1;for(let i=1;i<=k;i++)a=a*(n-i+1)/i;return a};
const pc=m=>{let n=0;for(;m;m&=m-1)n++;return n};
function expected(p,r,a){let out=[];for(let j=1;j<=r;j++){let b=Math.min(j,r-j+1);for(let i=0;i<b;i++){let k=b-i,v=a;while(k%p===0){v++;k/=p}for(let j=0;j<C(r,i)-C(r,i-1);j++)out.push(v);}}return out.sort((x,y)=>x-y);}
let count=0;
for(const p of[2,3,5,7])for(let r=1;r<=6;r++)for(const a of[1,2]){
const n=1<<r,P=BigInt(p),R=P**12n,c=P**BigInt(a),mod=x=>((x%R)+R)%R;
const A=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>i!==j&&(i&j)===i?mod(c**BigInt(pc(j^i))):0n));
const val=x=>{if(!x)return 12;let e=0;while(x%P===0n){x/=P;e++;}return e;};
const inv=x=>{let a=x,b=R,u=1n,v=0n;while(b){let q=a/b;[a,b]=[b,a-q*b];[u,v]=[v,u-q*v];}if(a!==1n)throw Error("unit");return mod(u);};
const out=[];
for(let k=0;k<n;k++){
 let x=k,y=k,w=12;for(let i=k;i<n;i++)for(let j=k;j<n;j++){const s=val(A[i][j]);if(s<w){x=i;y=j;w=s;}}
 if(w===12)break;
 [A[k],A[x]]=[A[x],A[k]];for(let i=k;i<n;i++)[A[i][k],A[i][y]]=[A[i][y],A[i][k]];
 const d=P**BigInt(w),F=inv(A[k][k]/d);
 for(let i=k+1;i<n;i++){let h=mod(A[i][k]/d*F);if(h)for(let j=k+1;j<n;j++)A[i][j]=mod(A[i][j]-h*A[k][j]);A[i][k]=0n;}
 out.push(w);
}
if(out.join()!==expected(p,r,a).join())throw Error(JSON.stringify([p,r,a,out]));
count++;
}
console.log(count,"exact prime-power matrix replays");
