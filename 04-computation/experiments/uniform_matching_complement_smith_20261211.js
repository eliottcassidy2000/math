// node uniform_matching_complement_smith_20261211.js
'use strict';
function subsets(S,k){if(!k)return [[]];return S.flatMap((x,j)=>subsets(S.slice(j+1),k-1).map(Y=>[x,...Y]));}
function matchings(S,k){if(!S.length)return [[]];const [x,...R]=S;return subsets(R,k-1).flatMap(Y=>matchings(R.filter(z=>!Y.includes(z)),k).map(M=>[[x,...Y].join(','),...M]));}
function smith(A){
 const R=A.length,C=A[0].length,out=[];
 A=A.map(row=>row.map(BigInt));
 for(let k=0;k<Math.min(R,C);k++){
   let i=k;while(i<R&&!A[i].slice(k).some(Boolean))i++;if(i===R)break;
   let j=A[i].findIndex((u,v)=>v>=k&&u!==0n);
   [A[i],A[k]]=[A[k],A[i]];
   for(const row of A)[row[j],row[k]]=[row[k],row[j]];
   pivot:while(1){
     for(i=k+1;i<R;i++)if(A[i][k]){const q=A[i][k]/A[k][k];for(j=k;j<C;j++)A[i][j]-=q*A[k][j];if(A[i][k])[A[i],A[k]]=[A[k],A[i]];continue pivot;}
     for(j=k+1;j<C;j++)if(A[k][j]){const q=A[k][j]/A[k][k];for(i=k;i<R;i++)A[i][j]-=q*A[i][k];if(A[k][j])for(const row of A)[row[j],row[k]]=[row[k],row[j]];continue pivot;}
     for(i=k+1;i<R;i++)for(j=k+1;j<C;j++)if(A[i][j]%A[k][k]){for(let z=k;z<C;z++)A[k][z]+=A[i][z];continue pivot;}
     break;
   }
   out.push(Number(A[k][k]<0n?-A[k][k]:A[k][k]));
 }
 return out;
}
const out=[];
for(let [n,k] of [[4,2],[6,2],[8,2],[10,2],[6,3],[9,3],[8,4]]){
 const S=Array.from({length:n},(_,i)=>i),M=matchings(S,k),E=subsets(S,k).map(X=>X.join(','));
 const A=E.map(e=>M.map(m=>+m.includes(e)));
 const a=smith(A),b=smith(A.map(row=>row.map(x=>1-x))),r=n===2*k?M.length:E.length-n+1,d=subsets(S.slice(1),k-1).length-1;
 if(a.length!==r||a.some(x=>x!==1)||b.length!==r||b.at(-1)!==d||b.slice(0,-1).some(x=>x!==1))throw Error([n,a,b]);
 out.push([n,k,M.length,r,b.at(-1)]);
}
console.log(out);
