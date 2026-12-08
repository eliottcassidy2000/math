const gamma=0.5772156649015328606;
const zeroWeight=2+gamma-Math.log(4*Math.PI);
const bias=2*(2-Math.SQRT2)/3;
const amp=(2+Math.SQRT2)*zeroWeight;
const lower=bias-amp,upper=bias+amp;
if(!(lower>.2328&&upper<.5483&&2/3-zeroWeight>.6204))throw Error('constants');
console.log({zeroWeight,bias,amp,lower,upper,areaDeficit:2/3-zeroWeight});
const h=Math.log(2);
for(const b of [.501,.55,.753,1-1e-3]){
 const a=Math.ceil(2/Math.expm1(h*(b-.5)));
 const m=1-a*Math.expm1(h*(b-.5));
 if(m>=0)throw Error('did not reverse real zero');
 console.log({beta:b,a,realPoleMultiplier:m});
}
for(let X=2;X<=100;X++){
 const weights=u=>Math.max(1-u*.5,0)-2*Math.max(1-u,0);
 for(let n=1;n<=2*X;n++){
  const v=(Math.max(2*X-n,0)/4-Math.max(X-n,0))/X*2;
  if(Math.abs(v-weights(n/X))>1e-12)throw Error('dyadic area identity');
 }
}
