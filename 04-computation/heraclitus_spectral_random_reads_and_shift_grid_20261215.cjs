"use strict";
const ok=(v,m)=>{if(!v)throw Error(m)};
{
function* perms(a){if(!a.length){yield [];return}for(let i=0;i<a.length;i++)for(const q of perms(a.filter((_,j)=>i!==j)))yield [a[i],...q]}
function cap(m){let p=[...perms(Array.from({length:m},(_,i)=>i))],T=p.length,qs=Array(m*m).fill(0n),even=0n,weight=new Map();
p.forEach((a,k)=>{let one=1n<<BigInt(k);a.forEach((v,i)=>qs[i*m+v]|=one);let x=0;for(let i=0;i<m;i++)for(let j=i+1;j<m;j++)x^=+(a[i]>a[j]);if(!x)even|=one;});
function cnt(x){if(weight.has(x))return weight.get(x);let y=x,i=0;for(;y;y&=y-1n)i++;weight.set(x,i);return i}
let calls=0;const memo=new Map();function dp(S){if(!(S&even)||!(S&~even))return 0;if(memo.has(S))return memo.get(S);calls++;const L=cnt(S);let best=Infinity,seen=new Set();for(let q of qs){const x=S&q;if(!x||x===S||seen.has(x))continue;seen.add(x);const y=S^x;seen.add(y);best=Math.min(best,L+dp(x)+dp(y));}memo.set(S,best);return best;}
return {m,best:dp((1n<<BigInt(T))-1n)/T,calls};}
for(const [m,z] of [[1,0],[2,1],[3,2.5],[4,113/24]])ok(cap(m).best===z,"parity optimum");
}
{
function* perms(a){if(!a.length){yield [];return}for(let i=0;i<a.length;i++)for(const q of perms(a.filter((_,j)=>i!==j)))yield [a[i],...q]}
function cap(m){let p=[...perms(Array.from({length:m},(_,i)=>i))],T=p.length,qs=Array(m*m).fill(0n),even=0n,cost=[],weight=new Map();
p.forEach((a,k)=>{let one=1n<<BigInt(k);a.forEach((v,i)=>qs[i*m+v]|=one);let used=new Set(),co=0;for(let i=0;i<m;i++)if(!used.has(i)){co++;for(let j=i;!used.has(j);j=a[j])used.add(j)}; cost[co]=(cost[co]??0n)|one;});
function cnt(x){if(weight.has(x))return weight.get(x);let y=x,i=0;for(;y;y&=y-1n)i++;weight.set(x,i);return i}
let calls=0;const memo=new Map();function dp(S){if(cost.some(c=>(S&c)===S))return 0;if(memo.has(S))return memo.get(S);calls++;const L=cnt(S);let best=Infinity,seen=new Set();for(let q of qs){const x=S&q;if(!x||x===S||seen.has(x))continue;seen.add(x);const y=S^x;seen.add(y);best=Math.min(best,L+dp(x)+dp(y));}memo.set(S,best);return best;}
return {m,best:dp((1n<<BigInt(T))-1n)/T,calls};}
for(const [m,z] of [[1,0],[2,1],[3,2.5],[4,113/24]])ok(cap(m).best===z,"cycle count optimum");
}
function* perm(a){if(!a.length){yield [];return}for(let i=0;i<a.length;i++)for(const p of perm(a.filter((_,j)=>j!==i)))yield [a[i],...p]}
function go(m){
 const ps=[...perm(Array.from({length:m},(_,i)=>i))];
 let negatives=0;
 for(const p of ps){const unused=Array.from({length:m},(_,i)=>i);for(const j of p){const a=unused.indexOf(j);negatives+=a;unused.splice(a,1)}}
 ok(negatives/ps.length===m*(m-1)/4,"negative count");
 let best2=0,best3=0;
 if(m<=4)for(let mask=0;mask<2**(m*m);mask++){
  let max=0;for(let a=0;a<m;a++)for(let b=a+1;b<m;b++)for(let c=0;c<m;c++)for(let d=c+1;d<m;d++)
   max=Math.max(max,((mask>>(m*a+c))&1)+((mask>>(m*a+d))&1)+((mask>>(m*b+c))&1)+((mask>>(m*b+d))&1));
  let k=0;for(let x=mask;x;x&=x-1)k++;
  if(max<=2)best2=Math.max(best2,k);
  if(max<=1)best3=Math.max(best3,k);
 }
 if(m<=4)ok(best2===2*m-2&&best3===1,"fixed fault banks");
}
for(let m=2;m<=7;m++)go(m);
let grids=0;
function fdiv(a,b){return Math.floor(a/b)}
for(let n=1;n<=12;n++)for(let R=1;R<=16;R++)for(let a=-R;a<=R;a++)for(let b=a;b<=a+2*R;b++){
 let k=0;for(let j=0;j<n;j++)k+=+(fdiv(n*a+j*R,n*R)!==fdiv(n*b+j*R,n*R));
 ok(Math.abs(k*R-n*Math.min(R,b-a))<=R,"grid accuracy");grids++;
}
console.log({permutationsThrough:7,exhaustiveTreesAndFixedBoardsThrough:4,grids});
