// Node.js; exact elimination over a sufficiently deep 2-adic quotient.
function smith(a,n){
  const q=2**a, mask=(1n<<BigInt(a*n+1))-1n;
  const C=[1n];for(let j=1;j<=n;j++)C.push(j<=q?C[j-1]*BigInt(q-j+1)/BigInt(j):0n);
  const A=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>j<=i?C[i-j+1]&mask:0n));
  const v=x=>{if(!x)return Infinity;let z=0;while(!(x&1n)){z++;x>>=1n}return z};
  const s=[];
  for(let k=0;k<n;k++){
    let r=k,c=k,b=Infinity;
    for(let i=k;i<n;i++)for(let j=k;j<n;j++){let x=v(A[i][j]);if(x<b){b=x;r=i;c=j}}
    if(!Number.isFinite(b))throw Error('insufficient precision');
    [A[k],A[r]]=[A[r],A[k]];
    for(let i=k;i<n;i++)[A[i][k],A[i][c]]=[A[i][c],A[i][k]];
    s.push(b);const u=A[k][k]>>BigInt(b);
    for(let i=k+1;i<n;i++){const z=A[i][k]>>BigInt(b);if(z)for(let j=k+1;j<n;j++)A[i][j]=(u*A[i][j]-z*A[k][j])&mask}
  }return s;
}
function law(a,n){
  if(!a)return Array(n).fill(0);
  const e=2**(a-1);
  if(n<=e)return law(a-1,n).map(x=>x+1);
  const s=[];for(let i=1;i<=a;i++){
    const E=2**(i-1), M=E-1, k=Math.floor((n-M)/E), r=n-M-k*E;
    s.push(...Array(E-r).fill(k+a-i),...Array(r).fill(k+a-i+1));
  }
  s.sort((x,y)=>x-y);
  while(s.length<n)s.unshift(0);
  while(s.length>n){if(s.shift()!==0)throw Error('nonzero padding')}
  return s;
}
let count=0;
for(let a=1;a<=7;a++)for(let n=1;n<=2**a;n++){
  const s=smith(a,n), t=law(a,n);
  if(s.join()!==t.join())throw Error(JSON.stringify({a,n,s,t}));
  count++;
}
console.log(count+' exact truncation checks passed');
