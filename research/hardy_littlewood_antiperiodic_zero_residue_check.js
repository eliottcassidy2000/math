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
