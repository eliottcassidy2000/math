function replay(){
 function choose(n,j){let a=1n;for(let i=1;i<=j;i++)a=a*BigInt(n-i+1)/BigInt(i);return a}
 let tested=0;
 for(const b of [3,4,5,6,7,12]) for(let L=2;L<=4;L++) for(let R=1;R<b;R++){
  if(b**L*R*L>25000)continue;
  const m=b**L+1,k=2*L*R,D=Array.from({length:k+1},()=>new Map);D[0].set(0,1n);
  let p=1;for(let i=0;i<k;i++){for(let h=i;h>=0;h--)for(const [v,n] of D[h]){
    const q=(v+p)%m;D[h+1].set(q,(D[h+1].get(q)??0n)+n);
  }p=p*b%m;}
  let f=[1n];for(let j=0;j<L;j++){let g=Array(f.length+R).fill(0n);for(let u=0;u<f.length;u++)for(let i=0;i<=R;i++)g[u+i]+=f[u]*choose(R,i)**2n;f=g;}
  for(let h=0;h<=k;h++){let expected=h%2?0n:f[h/2];if((D[h].get(0)??0n)!==expected)throw Error("count");}
  if(b%6===0)for(let u=0;u<m;u++){
   const B=BigInt(b),M=BigInt(m),a=B**BigInt(L+2),S=6n*M-1n,n=a*BigInt(u)+S;
   if(n%6n!==5n||S+2n>=a||((n+1n)%M===0n)!==(u===0))throw Error("suffix");
  }
  tested++;
 }
 return tested;
}
console.log(replay()+" exact modulus/block-count checks passed");

const b=6,m=1295,k=12,H=10;
let D=Array.from({length:H+1},()=>new Map);D[0].set(0,1);
let v=1;
for(let j=0;j<k;j++){
 for(let h=Math.min(H-1,j);h>=0;h--)for(const [x,n] of D[h]){
  const y=(x+v)%m;D[h+1].set(y,(D[h+1].get(y)??0)+n);
 }
 v=v*b%m;
}
let all=0,A=0,B=0,AB=0;
for(const [x,n] of D[H]){
 all+=n;
 if(x%37===0)A+=n;
 if(x%35===0)B+=n;
 if(x===0)AB+=n;
}
const S=6437;
if(String([all,A,B,AB,D[H].size])!=="66,18,36,0,10"||S%37!==36||S%35!==32||S%6!==5||S+2>=b**6)throw Error("joint fixture");
console.log("66 words, 18 and 36 separate hits, zero shared hits");
