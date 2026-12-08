'use strict';
const H=(A)=>{
 const n=A.length,m=1<<n, dp=new Uint32Array(m*n);
 for(let i=0;i<n;i++)dp[(1<<i)*n+i]=1;
 for(let s=1;s<m;s++)for(let i=0;i<n;i++)if(dp[s*n+i]){
  for(let a=A[i]&~s;a;a&=a-1){
   const b=a&-a,j=31-Math.clz32(b);
   dp[(s|b)*n+j]+=dp[s*n+i];
  }
 }
 return Array.from(dp.slice((m-1)*n)).reduce((a,b)=>a+b,0);
};
const check=(x,m)=>{if(!x)throw Error(m)};

const fixtures={
  3:[2,4,1],
  5:[8,1,3,6],
  35:[92,101,64,102,110,5,32],
  49:[38,36,32,71,47,72,23],
  63:[128,249,75,241,197,213,129,4],
  343:[166,184,26,209,225,140,167,4]
};
for(const [h,A] of Object.entries(fixtures)){
 check(A.every((v,i)=>!(v>>i&1)&&A.every((u,j)=>i===j||((v>>j&1)+(u>>i&1)===1))),'tournament');
 check(H(A)===+h,'exact count '+h);
}
function grade(a,e,b,P,Q){
 const d=Array.from({length:a+1},()=>Array.from({length:e+1},()=>Array(b+1).fill(-Infinity)));
 d[0][0][0]=0;
 // Minimal model: use only the seed counts named in the proof.
 for(let i=0;i<=a;i++)for(let j=0;j<=e;j++)for(let k=0;k<=b;k++){
  for(let x=0;x<=i;x++)for(let y=0;y<=j;y++)for(let z=0;z<=k;z++){
   const nn=x+y+z;if(!nn)continue;
   const special=(x===1&&y===0&&z===0)||(y===2&&x===0&&z===0)||(y===3&&x===0&&z===0)||(x===2&&y===1&&z===0)||(P&&x===0&&y===0&&z===1)||(Q&&x===0&&y===1&&z===1);
   if(special)d[i][j][k]=Math.max(d[i][j][k],1+d[i-x][j-y][k-z]);
  }
 }
 return d[a][e][b];
}
for(const P of [false,true])for(const Q of [false,true])
 for(let a=0;a<=3;a++)for(let e=0;e<=7;e++)for(let b=0;b<=3;b++){
  const tight=e%2===0?(b===0||P):((e>=3&&(b===0||P))||(Q&&b>=1&&(b===1||P)));
  check((grade(a,e,b,P,Q)===a+b+Math.floor(e/2))===tight,'tight grade');
 }
console.log('six exact tournament fixtures and 512 tight-grade model cases');
