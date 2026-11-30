'use strict';
const assert=require('node:assert/strict');
function hp(a){let n=a.length,M=1<<n,d=new Float64Array(M*n);for(let j=0;j<n;j++)d[(1<<j)*n+j]=1;for(let s=1;s<M;s++)for(let t=s;t;t&=t-1){let j=31-Math.clz32(t&-t),x=d[s*n+j];if(x)for(let u=a[j]&~s;u;u&=u-1){let k=31-Math.clz32(u&-u);d[(s|(1<<k))*n+k]+=x;}}let h=0;for(let j=0;j<n;j++)h+=d[(M-1)*n+j];return h}

function orient(n,forward){let a=Array(n).fill(0);for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){if(forward(i,j))a[i]|=1<<j;else a[j]|=1<<i}return a;}
function ribbon(seams){let ends=[0];for(let t of seams)ends.push(ends.at(-1)+t+1);return [orient(ends.at(-1)+1,(i,j)=>!ends.some((v,k)=>v===i&&ends[k+1]===j)),ends];}
function covers(a){let n=a.length,N=(1<<n)-1,H=[];
for(let s=0;s<=N;s++){let v=[];for(let j=0;j<n;j++)if(s>>j&1)v.push(j);let b=v.map(i=>v.reduce((x,j,k)=>x|(((a[i]>>j)&1)<<k),0));H[s]=b.length?hp(b):1;}
return [H[N],H.reduce((s,x,i)=>s+x*H[N^i],0)];}
function reads(a,b){a=BigInt(a);b=BigInt(b);let x=2n**a,y=2n**b;
return [(1n+x)*(1n+y),8n*x*y+4n*y*(3n**a-1n)+4n*x*(3n**b-1n)+2n*(3n**(a+b)+1n)];}
function frame(k,m,upper){const n=m+8, tags=k===0?[2,...Array(m).fill(0),3,0,3,3,3]:[1,0,...Array(m).fill(1),3,2,3,3];
return orient(n,(i,j)=>{if(i===0&&j===1)return false;if(i>=2)return true;
let f=Boolean(tags[j-2]>>i&1);
let mark=k===0?i===0&&j>=n-2:i===0&&j===m+4||i===1&&j===n-1;
return upper&&mark?!f:f;});}
for(let k=0;k<2;k++)for(let m=1;m<=3;m++){
 let q=2**m,h=k===0?6*q+5:15*q+1;
 assert.equal(hp(frame(k,m,false)),h);assert.equal(hp(frame(k,m,true)),7*h);
}
// For two apices there are at most three runs. Nonempty-run coefficients
// are universal, and these checks determine them (matrix has nonzero determinant).
for(let a=1;a<=3;a++)for(let b=a;b<=4;b++)assert.deepEqual(covers(ribbon([a,b])[0]).map(BigInt),reads(a,b));
let seen=new Set();
for(let a=1;a<=100;a++)for(let b=a;b<=100;b++){
 let h=reads(a,b)[0];assert(!seen.has(h));seen.add(h);
 let bits=[];for(let j=1;(h>>BigInt(j))>0n;j++)if(h>>BigInt(j)&1n)bits.push(j);
 let decoded=bits.length===3?bits.slice(0,2):bits.length===2?[bits[0]-1,bits[0]-1]:[1,1];
 assert.deepEqual(decoded,[a,b]);
}
function N(x){let s=0;for(let i=-Math.floor(Math.sqrt(x));i*i<=x;i++)s+=1+2*Math.floor(Math.sqrt(x-i*i));return s;}
for(let x=0;x<=1200;x++){let C=0,D=0;for(let a=1;2*a*a<=x;a+=2)for(let b=a;a*a+b*b<=x;b+=2){C++;D+=a===b;}
assert.equal(8*C-4*D,N(x/2)-N(x/4));}
function inverse(Z){let k=(Z-1n)/2n,ds=[];while(k>0n){let d=Number((k-1n)%3n);ds.push(d);k=(k-1n-BigInt(d))/3n;}return ds.reverse();}
function install(ds){let m=-1, intervals=[];for(let d of ds){intervals.push([m+1,m+2]);m+=2;for(let j=0;j<d;j++)intervals.push([0,++m]);}return [m,intervals];}
function expected(ds){let z=1n;for(let d of ds)z=3n*z+2n*BigInt(d);return z;}
for(let v=1n;v<=10001n;v+=2n){let ds=inverse(v);assert.equal(expected(ds),v);if(v<=451n){
 let [m,I]=install(ds);if(m<0)continue;let [a,ends]=ribbon(Array(m).fill(1));
 let V=I.map(([u,w])=>{let v=ends.slice(u,w+1).reverse();if((w-u)%2)v.push(ends[u]+1);
 assert(v.length>=3&&v.length%2);
 for(let j=0;j<v.length;j++)assert(a[v[j]]>>v[(j+1)%v.length]&1);
 return new Set(v);});
 function z(j,S){if(j===V.length)return 1n;let r=z(j+1,S);if([...V[j]].every(i=>!S.has(i)))r+=2n*z(j+1,new Set([...S,...V[j]]));return r;}
 assert.equal(z(0,new Set()),v);
 }}
let [literal]=ribbon([2,2]);
function plug(t,k,m){const a=frame(k,m,false),i=k===0?3:4;
for(let v=0;v<m;v++)for(let w=0;w<m;w++)if(v!==w){a[i+v]&=~(1<<(i+w));if(t[v]>>w&1)a[i+v]|=1<<(i+w);}
return a;}
assert.equal(hp(plug(literal,0,literal.length)),3413);
let C=[36,17,2,7,13,30];assert.deepEqual(covers(C),[31,328]);
function prime(p){for(let d=2n;d*d<=p;d++)if(p%d===0n)return false;return p>1n;}
for(let [a,b,k,D0,Q0,p] of [[2,2,0,1n,1n,3413n],[4,8,1,1n,1n,23965549n],[2,4,0,31n,328n,7420727n]]){
 let [d,q]=reads(a,b);d*=D0;q*=Q0;assert.equal(k===0?6n*q+5n*d:15n*q+d,p);assert(prime(p));console.log(a,b,k,String(p),String(7n*p));
}
console.log('5,050 raw-height decodes, 1,201 disk identities, 5,001 marked inverses and 224 nonempty literal mark checks; raw scaffold + nontransitive filler checked by DP.');
