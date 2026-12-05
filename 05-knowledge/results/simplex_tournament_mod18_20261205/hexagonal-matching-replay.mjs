import assert from 'node:assert/strict';
const core=(mask)=>{let A=Array(6).fill(0),k=0;for(let i=0;i<6;i++)for(let j=i+1;j<6;j++,k++)if(mask>>k&1)A[j]|=1<<i;else A[i]|=1<<j;return A;};
function pockets(A,X){const c=Array(8).fill(0);
 function perm(P,s){if(s!==63){for(let i=0;i<6;i++)if(!(s>>i&1))perm([...P,i],s|1<<i);return;}
  for(let b=0;b<128;b++){let r=0,ok=true;for(let k=0;k<=6;k++)if(b>>k&1){
    if(k>0&&(X>>P[k-1]&1)||k<6&&!(X>>P[k]&1)){ok=false;break;}r++;
  }else if(k>0&&k<6&&!(A[P[k-1]]>>P[k]&1)){ok=false;break;}
  if(ok)c[r]++;
  }
 }perm([],0);return c;
}
const A=core(270),B=core(1374),X=27;
assert.deepEqual(pockets(A,X),[23,89,91,24,0,0,0,0]);assert.deepEqual(pockets(B,X),[25,91,91,24,0,0,0,0]);
function extend(A,m,reverse){let n=6+m,I=(1<<n)-1,S=I^63;
 const Z=[...A.map((r,i)=>r|(((X>>i)&1)?0:S)),...Array(m).fill(X)];
 for(let i=6;i<n;i++)for(let j=i+1;j<n;j++)if(reverse&&i%2===0&&j===i+1)Z[j]|=1<<i;else Z[i]|=1<<j;
 return Z;
}
function ham(a){let n=a.length,N=(1<<n)-1,D=new Float64Array((N+1)*n);for(let i=0;i<n;i++)D[(1<<i)*n+i]=1;
 for(let m=1;m<N;m++)for(let i=0;i<n;i++)if(D[m*n+i])for(let s=a[i]&~m;s;){let y=s&-s;s^=y;D[(m|y)*n+31-Math.clz32(y)]+=D[m*n+i];}
 return D.slice(N*n).reduce((a,b)=>a+b);
}
function pc(x){let n=0;for(;x;x&=x-1)n++;return n;}
for(let k=1;k<=4;k++){let m=2*k,U=extend(A,m,true),V=extend(B,m,false),N=6+m;
 const path=[...Array.from({length:k},(_,i)=>6+2*i),0,1,2,...Array.from({length:k},(_,i)=>7+2*i),3,4,5];
 for(let j=0;j<N-1;j++)assert.equal((U[path[j]]&V[path[j]])>>path[j+1]&1,1);
 for(let i=0;i<N;i++){assert.equal((pc(U[i])+N-1-i)%2,1);assert.equal((pc(V[i])+N-1-i)%2,0);assert.equal(pc(U[i]^V[i]),1);}
 assert.equal(ham(U),24*9**k+19*4**k-21);assert.equal(ham(V),ham(U)+2);
}
function seq(d,X){let a=[0],v=1n;for(let j=1;v<=BigInt(X);j++){a.push(Number(v));v=v*BigInt(j+d)/BigInt(j);}return a;}
function census(X,hex){
 const [a,b,c,d,e]=[2,3,6,18,36].map(j=>seq(j,X)),A=hex?a.filter((_,j)=>j===0||j%2):a;
 const mark=new Uint8Array(X+1);
 for(const z of c)for(const y of b){let w=z+y;if(w>X)break;for(const x of A){if(x+w>X)break;mark[x+w]=1;}}
 const have=(n,s)=>s<=n&&mark[n-s];
 const first=d.slice(0,4),ext=[...new Set(first.flatMap(x=>e.map(y=>x+y)))].sort((a,b)=>a-b);
 const misses4=[],misses5=[];let limited=0,two=0;
 for(let n=0;n<=X;n++){
  if(!hex&&!first.some(s=>have(n,s))){limited++;if(ext.some(s=>have(n,s)))two++;}
  if(d.some(s=>have(n,s)))continue;
  misses4.push(n);
  if(!d.some(x=>x<=n&&e.some(y=>have(n,x+y))))misses5.push(n);
 }return {misses4,misses5,limited,two};
}
if(process.argv.includes('--full')){
 const r=census(100000000,false);assert.deepEqual(r,{misses4:[],misses5:[],limited:14,two:14});
 const h=census(20000000,true);assert.deepEqual(h.misses4,[9280,65223]);assert.deepEqual(h.misses5,[]);
 console.log({triangular:r,hexagonal:h});
}else console.log({matching:'verified at m=2,4,6,8; pass --full for both large prefix checks'});
