# First coefficient moves while all higher seam reads stay fixed

Use [the exact marked subset convolution](https://github.com/eliottcassidy2000/math/blob/d1376e2a3f76b85b9197174afe2a8c0ecb1ca234/research/chan-pak-permanent-probe-flexible-first-moment.md), with j homogeneous sources and j sinks and identity cross matrix (the only backward cross edges are the named sink→source matching). The j=1,2,3 frames have respectively 1,2,9 distinct coefficient lists; in each case the higher coefficients determine c_1. At j=4 there are 100 lists and 97 higher profiles; exactly three fibers allow c_1 to vary, each with two values. The following are literal row witnesses for the two internal shores. Encode the orientation of each shore by a lexicographic bit mask (lower vertex to higher is 0, reverse is 1); concatenate the source bits then sink bits, starting at the least significant bit.
```
higher c_2,...,c_5     c_1 pair       frame masks
1762,1046,270,24       1321,1327      4082,4075
1620,972,258,24        1213,1219      4054,4078
1963,1088,270,24       1579,1599      3796,3819
```
Hence the first moment can be changed independently at eight added vertices. With any old tournament the three paired frame differences are respectively 6H(T),6H(T),20H(T); gcd of the independent increments is 2H(T). This does not manufacture a +2 gate on an arbitrary large base, since the old Hamilton count multiplies the difference, nor does it exclude other cross matrices at smaller order.

```js
function scan(j){
 const n=2*j,N=1<<n,full=N-1,S=(1<<j)-1,T=full^S;
 let groups=new Map,coef=new Set(),dist=new Map,nBits=j*(j-1)/2;
 for(let m=0;m<1<<(2*nBits);m++){
 let row=Array(n).fill(0),b=0;
 for(let a=0;a<2;a++)for(let x=0;x<j;x++)for(let y=x+1;y<j;y++,b++)if(m>>b&1)row[a*j+y]|=1<<(a*j+x);else row[a*j+x]|=1<<(a*j+y);
 for(let x=0;x<j;x++)for(let y=0;y<j;y++)if(x===y)row[j+y]|=1<<x;else row[x]|=1<<(j+y);
 let D=new Float64Array(n*N),G=new Float64Array(n*N),A=Array(N).fill(0),B=A.slice(),C=A.slice();A[0]=B[0]=1;
 for(let i=0;i<n;i++){D[(1<<i)*n+i]=1;if(i>=j)G[(1<<i)*n+i]=1;}
 for(let s=1;s<N;s++)for(let i=0;i<n;i++){let d=D[s*n+i],g=G[s*n+i];if(i<j){A[s]+=d;C[s]+=g}B[s]+=g;if(!d&&!g)continue;for(let t=row[i]&~s;t;t&=t-1){let l=t&-t,y=31-Math.clz32(l);D[(s|l)*n+y]+=d;G[(s|l)*n+y]+=g;}}
 let c=[],P=A;
 for(let r=1;r<=j+1;r++){
 let v=0;for(let s=0;s<N;s++)v+=P[s]*B[full^s];c.push(v);
 if(r<=j){let Q=Array(N).fill(0);for(let s=0;s<N;s++)if(P[s])for(let f=full^s,t=f;t;t=(t-1)&f)if(C[t])Q[s|t]+=P[s]*C[t];P=Q;}
 }
 const key=c.slice(1).join();if(!groups.has(key))groups.set(key,new Map);groups.get(key).set(c[0],m);coef.add(c.join());
 }
 let L=[];for(let [key,M] of groups)if(M.size>1)L.push({key,v:[...M].sort((a,b)=>a[0]-b[0])});L.sort((a,b)=>b.v.length-a.v.length);
 return {j,n:coef.size,groups:groups.size,best:L.slice(0,8)};
}
for(let j=1;j<=4;j++)console.log(scan(j));
```
The code enumerates all labeled internal shores, computes endpoint-path counts on each subset of the fixed frame, and evaluates the convolution. It does not enumerate the old tournament. The top coefficient remains j! in every case.
