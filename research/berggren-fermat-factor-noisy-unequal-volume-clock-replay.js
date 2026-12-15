// Exhaustive cross-phase Hamming distance over a full p=5 period at four digits.
const p=5, K=4, period=4*p**(K-1), mod=p**(K+2), seq=[];
for(let t=16,r=0;r<period+126;r++,t=t*t%mod){
  const u=(t-1)/p;
  seq.push((4*t*(t+1)%p**K)*u*u%p**K);
}
let seed=43112;
const rand=n=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed%n;};
function threshold(v){
  if(!v)return Infinity;
  if(v%4)return 3;
  let k=0;
  while(v%5===0){k++;v/=5;}
  return 4+k;
}
for(let s=0;s<70;s++){
  const N=2+rand(7),L=Array.from({length:N},()=>rand(120)),D=Array.from({length:N},()=>1+rand(4));
  const predicted=N-Math.max(...D.map((depth,j)=>D.filter((h,i)=>h<=depth&&h<threshold(Math.abs(L[i]-L[j]))).length));
  let observed=N;
  for(let a=0;a<period;a++)for(let b=a+1;b<period;b++)if(a%4!==b%4){
    let d=0;
    for(let i=0;i<N;i++)d+=+(seq[a+L[i]]%p**D[i]!==seq[b+L[i]]%p**D[i]);
    observed=Math.min(observed,d);
  }
  if(predicted!==observed)throw new Error(JSON.stringify({predicted,observed,L,D}));
}
console.log("70 full-period mixed-precision banks checked");
