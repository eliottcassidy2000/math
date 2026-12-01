
function affine(p,nodeCap){
const n=p+1, a=new Int16Array(n*n).fill(-1), cons=Array.from(a,()=>[]);
for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)for(let k=0;k<n;k++)if(k!==i&&k!==j)for(let l=k+1;l<n;l++)if(l!==i&&l!==j){
let t=[i*n+k,i*n+l,j*n+k,j*n+l];
for(let q=0;q<4;q++)cons[t[q]].push(t);}
for(let i=1;i<n;i++){a[i]=0;a[i*n]=0;}
a[n+2]=0; // connect the two gauge stars by row 1 to column 2
const mod=x=>((x%p)+p)%p;
let count=0, nodes=0, flat=0, nonflat=0, witness=[null,null], start=Date.now();
function visit(){
if(++nodes>nodeCap)return;
let cell=-1, allowed, sz=p+1;
for(let i=0;i<n;i++)for(let j=0;j<n;j++)if(a[i*n+j]<0&&i!==j){
let idx=i*n+j, mask=(1<<p)-1;
for(const t of cons[idx]){
let x=0, u=0, sign=0, si=[1,-1,-1,1];
for(let q=0;q<4;q++){let v=t[q];if(v===idx)sign=si[q];else if(a[v]<0){u=1;break;}else x+=si[q]*a[v];}
if(!u)mask&=~(1<<mod(-x*sign));}
let z=0; for(let w=mask;w;w&=w-1)z++;
if(!z)return;
if(z<sz){sz=z;cell=idx;allowed=mask;}}
if(cell<0){count++;let bad=false;
for(let i=1;i<n;i++)for(let j=i+1;j<n;j++)if(a[i*n+j]!==a[j*n+i])bad=true;
if(bad)nonflat++;else flat++;
witness[+bad]??=Array.from(a);return;}
for(let r=0;r<p&&nodes<=nodeCap;r++)if(allowed>>r&1){a[cell]=r;visit();a[cell]=-1;}
}
visit();return {p,nodes,count,flat,nonflat,witness,ms:Date.now()-start};
}

for(const [p,expected] of [[3,[22,2,20]],[5,[960,0,960]]]){
 const r=affine(p,2000000);
 if(r.nodes>2000000||JSON.stringify([r.count,r.flat,r.nonflat])!==JSON.stringify(expected))throw Error(JSON.stringify(r));
 console.log(r);
}
