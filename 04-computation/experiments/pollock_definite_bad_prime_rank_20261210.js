// Primitive Pollock parameter rank strata, and normalized examples in both rank-zero tubes.
const result=[];
let state=1729;
function rand(n){state=(Math.imul(state,1664525)+1013904223)>>>0;return state%n;}
for(const p of [7,11,13,17]){
  const P=BigInt(p), mod=x=>Number((x%P+P)%P);
  const inv=Array.from({length:p},(_,u)=>{for(let k=1;k<p;k++)if((u*k)%p===1)return k;return 0;});
  const N=a=>{const s=a.reduce((v,x)=>v+x,0n);return (s**3n-a.reduce((v,x)=>v+x**3n,0n))/3n;};
  function gram(a,v){
    let A=[...a];const i=A.findIndex(x=>mod(x));if(i<0)throw Error("nonprimitive");
    [A[0],A[i]]=[A[i],A[0]];
    const pv=P**BigInt(v);const u=A[0];
    const mat=Array.from({length:4},()=>Array(4).fill(0));
    for(let j=0;j<3;j++)for(let k=0;k<3;k++){
      const x=A[j+1]*A[k+1]+(j===k?u*A[j+1]:0n);
      if(x%pv)throw Error("bad v");
      mat[j][k]=mod(x/pv)*inv[mod(u)]%p;
    }
    const b=N(a);if(b%pv)throw Error("bad N v");
    mat[3][3]=mod(-b/pv);return mat;
  }
  function rank(A){
    let r=0;
    for(let col=0;col<4;col++){
      let j=r;while(j<4&&!A[j][col])j++;
      if(j===4)continue;
      [A[j],A[r]]=[A[r],A[j]];const u=inv[A[r][col]];
      for(j=r+1;j<4;j++){
        const x=A[j][col]*u%p;
        for(let k=col;k<4;k++)A[j][k]=(A[j][k]+p*p-x*A[r][k])%p;
      }
      r++;
    }
    return r;
  }
  const counts=Array(5).fill(0);
  for(let i=1;i<p**4;i++){
    const a=Array.from({length:4},(_,j)=>BigInt(Math.floor(i/p**j)%p));
    counts[rank(gram(a,0))]++;
  }
  if(counts[0]!==10*(p-1)||counts[1])throw Error("wrong rank profile");
  for(let v=1;v<=3;v++)for(let i=0;i<300;i++){
    const b=BigInt(rand(p)),c=BigInt(rand(p)),d=BigInt(rand(p));
    if(!(b||c||d))continue;
    const q=P**BigInt(v);
    for(const a of [[1n,q*b,q*c,q*d],[1n,-1n+q*(b-c-d),q*c,q*d]]){
      if(rank(gram(a,v))<2)throw Error("normalized rank less than two");
    }
  }
  result.push({p,counts});
}
console.log(JSON.stringify(result));
