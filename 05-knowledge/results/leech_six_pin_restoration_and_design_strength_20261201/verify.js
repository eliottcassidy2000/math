const assert=x=>{if(!x)throw Error("assertion failed")};
const N=1<<24,F=new Uint16Array(N);
const wt=x=>{x=x-((x>>>1)&0x55555555);x=(x&0x33333333)+((x>>>2)&0x33333333);return (((x+(x>>>4))&0x0f0f0f0f)*0x01010101)>>>24};
const g=[0,1,5,6,7,9,11].reduce((s,i)=>s|(1<<i),0);
let count=0;
for(let u=0;u<4096;u++){let x=0;for(let i=0;i<12;i++)if((u>>i)&1)x^=g<<i;x|=(wt(x)&1)<<23;if(wt(x)===8){F[x]=1;count++}}
assert(count===759);
for(let s=1;s<N;s*=2)for(let b=0;b<N;b+=2*s)for(let j=b+s;j<b+2*s;j++) F[j]+=F[j-s];
const hist={},good16={},fourth={};let total=0;
for(let A=0;A<N;A++){
 const f=F[A];if(!f)continue;total++;
 const n=wt(A),q=A&-A,k=F[A^q];
 let ok=true;
 for(let W=A^q;W;W&=W-1)if(F[A^(W&-W)]!==k){ok=false;break;}
 if(n===16){const g=good16[f]??=[0,0];g[0]++;g[1]+=ok;}
 if(!ok)continue;
 const h=hist[n]??={};h[f]=(h[f]||0)+1;
 if(n<24&&n*(n-1)*(n-4)+16*f*(n-22)===0){
   const r=f-k;
   for(let U=A;U;U&=U-1){
      const i=U&-U;
      for(let V=U^i;V;V&=V-1){let j=V&-V;
         const p=f-F[A^i]-F[A^j]+F[A^i^j];assert(3*(16+32*p)===16*(n-1)+32*r);
      }
   }
   fourth[n]=(fourth[n]||0)+1;
 }
}
assert(total===8845181);
const expected={8:{1:759},12:{3:35420},14:{7:91080},15:{15:12144},16:{30:759},18:{45:113344},20:{130:10626},21:{210:2024},22:{330:276},23:{506:24},24:{759:1}};
assert(JSON.stringify(hist)===JSON.stringify(expected));
assert(JSON.stringify(fourth)==='{"8":759,"16":759}');
console.log({total,hist,good16,fourth});
