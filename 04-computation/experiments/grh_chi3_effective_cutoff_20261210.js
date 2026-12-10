// Outward rational checks supplementing grh_chi3_window_interval_20261210.js.
const ordinates=[8039,11249,15704,18261,20455,24059,26577,28218,30745,33897,35608,37551,39485,42616,44120,46274,47514,50375,52496,54193,55642,57584,60026,62206,63176,65294,66623,69513,70819,72656,74005,75622,78217,79637,81611,82470,84412,86327,88652,89646,91335,92753,94394,96874,98126,99533,101374,102116,104765,106246,107970,109137,110523,112154,114217,115898,117369,118299,120255,121278,123890,125010,126397,128052,128937,130811,133032,133990,135820,136826,138095,139998,141647,143638,144251,145919,147224,148603,150716,152318,153190,154815,156136,157148,159718,160568,162415,163417,164674,166066,167867,169598,170847,172307,173060,174971,175930,178256,179518,180431,182192,183086,184431,186467,188004,189001,190601,191630,192710,194664];
const W=10n**14n, ceil=(a,b)=>(a+b-1n)/b;
let head=0n;
for(let x of ordinates)head+=ceil(2n*10n**9n*W,BigInt(x)**3n);
if(head>=722n*W/100000n||BigInt(ordinates[0])<=8000n)throw Error("inverse-cube head");
if(3n*202n*100n*1000000n>=52n*100n*314n*195n**2n)throw Error("inverse-cube tail");
for(let [j,b] of [700n,560n,450n].entries()){
  const k=BigInt(3+2*j);
  if(100n**k*10n**6n>=127n**k*b*b)throw Error("r_j bound");
}
if(16n*30n*44n*55n<=11n*105n*1000n)throw Error("M0 lower");
const expLower=(n,d,k)=>{
  let den=1n;for(let i=1n;i<=k;i++)den*=i;
  let out=0n, p=1n;
  for(let j=0n;j<=k;j++){out+=n**j*d**(k-j)*den/p;p*=j+1n;}
  return [out,d**k*den];
};
const [log2a,log2b]=expLower(694n,1000n,5n);
if(log2a<=2n*log2b)throw Error("log 2 upper");
for(const [L,twos,ep,es,margin] of [[170n,40n,13n,69n,0n],[200n,48n,1n,50n,500n]]){
  if(L*1000n<=6n*twos*694n)throw Error("power tail");
  // ep and es are the upper bounds for higher powers and theta, in units 1e-5.
  if(52n*(L+2n)**2n*100000000n>=ep*11n*2n**twos)throw Error("higher powers");
  if(37200n*100000n>=es*11n*L**3n)throw Error("theta");
  // Extra 2 units cover the omitted u-tail and exponential truncation together.
  if(54n*10000n+(ep+es+2n+margin)*L>=3300n*L)throw Error("total margin");
}
console.log(JSON.stringify({headUpper:Number(head)/Number(W), thresholds:[170,200]}));
