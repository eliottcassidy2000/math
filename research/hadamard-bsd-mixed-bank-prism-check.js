
function bank(d,k,m){
 const A=[],B=[],Q=[];
 const add=(...q)=>Q.push(q.sort((a,b)=>a-b));
 for(let i=0;i<d;i++){A.push(2*i); B.push(2*i+1);}
 for(let i=0;i<d;i++)for(let j=i+1;j<d;j++)for(let l=0;l<d;l++){add(A[i],A[j],B[l]);add(B[i],B[j],A[l]);}
 for(let n=d;n<k;n++){
  const x=2*n,y=2*n+1;
  for(let i=0;i<n;i++)for(let s=0;s<d;s++){
   const a=A[i],b=B[(i+s)%n];
   if(s===d-1){add(x,y,a);add(x,y,b);}else{add(x,a,b);add(y,a,b);}
  }A.push(x); B.push(y);
 }
 for(let n=k;n<m;n++){
  const z=k+n;
  B.forEach((b,i)=>{for(let s=0;s<d;s++)add(z,b,A[(i+s)%k]);});B.push(z);
 }
 return Q;
}
function check(d,k,m){
 const Q=bank(d,k,m), N=k+m, D=(N-1)*(N-2)/2;
 if(Q.length!==d*(k*(k-1)+m*(m-1))/2||new Set(Q.map(q=>q.join(","))).size!==Q.length)throw Error("count");
 const E={},edge=(a,b)=>E[[a,b]]??0n;
 let j=0;for(let a=1;a<N;a++)for(let b=a+1;b<N;b++)E[[a,b]]=1n<<BigInt(j++);
 const bit=Q.map(([a,b,c])=>edge(a,b)^edge(a,c)^edge(b,c)), H=Array.from({length:D},(_,i)=>1n<<BigInt(i));let tests=0;
 function rank(omit){
  const B=[];let r=0;const S=new Set(omit);
  for(let t=0;t<Q.length;t++)if(!S.has(t)){
   let x=bit[t];for(let i=D-1;i>=0;i--)if(x&H[i]){if(B[i])x^=B[i];else{B[i]=x;r++;break;}}
  }
  if(r!==D)throw Error([d,k,m,omit,r]);tests++;
 }
 function visit(a,R){if(R.length===d-1){rank(R);return;}for(let i=a;i<Q.length;i++)visit(i+1,R.concat(i));}
 if(d<=3)visit(0,[]);else for(let t=0;t<500;t++){const S=new Set();let x=t+1;while(S.size<d-1){x=(Math.imul(x,1664525)+1013904223)>>>0;S.add(x%Q.length);}rank([...S]);}
 return {d,k,m,q:Q.length,rank:D,tests};
}
console.log([[3,4,4],[3,5,5],[3,4,5],[3,3,6],[4,5,5],[5,6,7]].map(x=>check(...x)));
