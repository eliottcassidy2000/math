const pairs=n=>Array.from({length:n},(_,i)=>Array.from({length:n-i-1},(_,k)=>[i,i+1+k])).flat();

function base(k){
 const n=k+5,A=new Int32Array(n);pairs(6).forEach(([a,b],j)=>{
  const f=!!(1336&(1<<j));const x=a===0?Array.from({length:k},(_,i)=>i):[k+a-1],y=k+b-1;
  for(const i of x)if(f)A[i]|=1<<y;else A[y]|=1<<i;
 });for(let i=0;i<k;i++)for(let j=i+1;j<k;j++)A[i]|=1<<j;
 return A;
}
function H(A){
 const n=A.length,d=new Int32Array((1<<n)*n),full=(1<<n)-1;
 for(let i=0;i<n;i++)d[(1<<i)*n+i]=1;
 for(let s=1;s<full;s++){let w=s;while(w){let vi=w&-w;w^=vi;let i=31-Math.clz32(vi),f=d[s*n+i];if(f){let b=A[i]&~s;while(b){let j=b&-b;b^=j;d[(s|j)*n+31-Math.clz32(j)]+=f;}}}}
 return d.slice(full*n).reduce((a,b)=>a+b);
}
function test(k){
 const A=base(k),n=A.length,h=H(A),d={};
 for(let s=0;s<1<<n;s++){
  const B=Int32Array.from([...A.map((r,i)=>r|((s>>i&1)<<n)),((1<<n)-1)^s]);
  const y=H(B)-h;if(y<=20)d[y]=(d[y]||0)+1;
 }
 if(JSON.stringify(d)!=='{"0":2}')throw Error('small attachment rows');
 return [k,h,d];
}
console.log('all one-vertex comparisons', [4,5,6,7].map(test));
