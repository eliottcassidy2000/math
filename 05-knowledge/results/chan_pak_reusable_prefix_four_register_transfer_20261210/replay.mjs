
function data(A){
 const n=A.length,all=(1<<n)-1;
 const E=Array.from({length:all+1},()=>new Int32Array(n)),S=Array.from({length:all+1},()=>new Int32Array(n)),H=new Int32Array(all+1);H[0]=1;
 for(let z=1;z<=all;z++)for(let i=0;i<n;i++)if(z>>i&1){let r=z^(1<<i);if(!r)E[z][i]=S[z][i]=1;else for(let j=0;j<n;j++)if(r>>j&1){if(A[j]>>i&1)E[z][i]+=E[r][j];if(A[i]>>j&1)S[z][i]+=S[r][j];}H[z]+=E[z][i];}
 return {all,E,S,H};
}
function boards(n,fn){
 const es=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)es.push([i,j]);
 for(let q=0;q<1<<es.length;q++){const A=Array(n).fill(0);
  es.forEach(([i,j],k)=>{if(q>>k&1)[i,j]=[j,i];A[i]|=1<<j;});fn(A);
 }
}
function coreRead(A){
 const {all,E,S,H}=data(A),r=all^1,b=H[r];
 let K=b;
 for(let m=r;m;m=(m-1)&r)for(let i=0;i<A.length;i++)if(A[i]&1)K+=E[m][i]*H[r^m];
 return [H[all],b,K,S[all][0]];
}
function leftRead(A,mask){
 const {all,E,S,H}=data(A);let B=0,X=0,Y=0,Q=0,F=0;
 for(let m=0;m<=all;m++){let t=all^m,em=0,st=0;for(let i=0;i<A.length;i++)if(mask>>i&1){em+=E[m][i];st+=S[t][i];}
  X+=H[m]*st;Y+=em*H[t];Q+=em*st;B+=H[m]*H[t];if(t===0)F=em;
 }
 return [H[all],B,X,Y,Q,F];
}
function join(A,C,S){
 const m=A.length,n=C.length;
 const R=A.map(x=>x|(((1<<n)-1)<<m)).concat(C.map(x=>x<<m));
 for(let j=0;j<m;j++)if(S>>j&1){R[j]^=1<<m;R[m]|=1<<j;}
 return R;
}

function check(A,C,mask){
 const [h,b,K,J]=coreRead(C),[d,B,X,Y,Q,F]=leftRead(A,mask);
 const D=data(A);let Z=0;for(let i=0;i<A.length;i++)if(mask>>i&1)Z+=D.S[D.all][i];
 const G=join(A,C,mask),v=A.length,perm=[v,...G.map((_,i)=>i).filter(i=>i!==v)];
 const C2=perm.map(i=>perm.reduce((m,j,k)=>m|((G[i]>>j&1)<<k),0));
 const out=coreRead(C2),want=[d*h+K*X-b*Q-F*J,d*b,B*K-b*Y,b*Z];
 if(out.join()!==want.join())throw Error("four-register mismatch");
 return out;
}
const fixed=[
 [[0],[48,25,59,49,32,2],1,41],
 [[0],[16,25,59,49,32,3],1,55],
 [[6,12,8,1],[0,5,1],13,67],
 [[2,0],[52,25,58,49,32,2],1,77],
 [[38,44,56,49,35,0],[0],3,89],
 [[38,44,56,49,35,0],[0],5,91],
];
for(const [A,C,m,w] of fixed){const x=check(A,C,m);if(x[0]!==w)throw Error("wrong witness");console.log(x);}
let seed=279319;function next(n){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return (seed>>>8)%n;}
function build(n){const A=Array(n).fill(0);for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(next(2))A[i]|=1<<j;else A[j]|=1<<i;return A;}
for(let i=0;i<1000;i++){const A=build(1+next(5));check(A,build(1+next(5)),next(1<<A.length));}
console.log("1000 arbitrary-core controls");
