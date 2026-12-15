// Finite replay of the Euclidean Smith spectrum.
// https://github.com/eliottcassidy2000/absolute-shtuka/blob/e940640c4de4a31d592719cdb4628d26594ce132/notes/roth-binomial-vertical-smith-euclidean-spectrum.md
const P=101, mod=x=>(x%P+P)%P;
const inverse=Array(P).fill(0);
for(let x=1;x<P;x++)for(let y=1;y<P;y++)if(x*y%P===1){inverse[x]=y;break;}
const E=(D,S)=>{const r=D%S;return Array(D-S).fill(0).concat(r?E(S,r).map(v=>v+D-r):Array(S).fill(D))};
function rankAt(D,S,k){
  const n=D*k, A=Array.from({length:n},()=>Array(n).fill(0));
  // Multiply by x^S-2y^S in the degree-D box x^D=y^D.
  for(let j=0;j<D;j++)for(let u=0;u<k;u++){
    const c=j*k+u,i=(j+S)%D,w=j+S>=D?D:0;
    if(u+w<k)A[i*k+u+w][c]=1;
    if(u+S<k)A[j*k+u+S][c]=P-2;
  }
  let t=0;
  for(let j=0;j<n;j++){
    let b=t; while(b<n&&!A[b][j])b++;
    if(b===n)continue;
    [A[b],A[t]]=[A[t],A[b]];
    const v=inverse[A[t][j]];
    for(let i=t+1;i<n;i++)if(A[i][j]){
      const c=A[i][j]*v%P;
      for(let l=j;l<n;l++)A[i][l]=mod(A[i][l]-c*A[t][l]);
    }
    t++;
  }
  return t;
}
let checks=0;
for(let D=2;D<=8;D++)for(let S=1;S<D;S++){
  const e=E(D,S);
  for(let k=1;k<=Math.max(...e)+1;k++){
    const expected=e.reduce((s,i)=>s+Math.max(0,k-i),0);
    if(rankAt(D,S,k)!==expected)throw Error([D,S,k,expected].join(" "));
    checks++;
  }
}
console.log(checks + " direct truncated rank checks");
