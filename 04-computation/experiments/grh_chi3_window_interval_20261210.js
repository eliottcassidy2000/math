// Fixed-point outward interval certificate for the conductor-3 prime window.
// Source: https://www.lmfdb.org/L/download_zeros/1-3-3.2-r1-0-0
// Each integer n encodes [n/1000,(n+1)/1000]. The complete list below 195
// was taken from the LMFDB positive ordinates by truncating after three digits.
// All comparisons are exact BigInt; conversion to Number is presentation only.
function replay() {
const ordinates=[8039,11249,15704,18261,20455,24059,26577,28218,30745,33897,35608,37551,39485,42616,44120,46274,47514,50375,52496,54193,55642,57584,60026,62206,63176,65294,66623,69513,70819,72656,74005,75622,78217,79637,81611,82470,84412,86327,88652,89646,91335,92753,94394,96874,98126,99533,101374,102116,104765,106246,107970,109137,110523,112154,114217,115898,117369,118299,120255,121278,123890,125010,126397,128052,128937,130811,133032,133990,135820,136826,138095,139998,141647,143638,144251,145919,147224,148603,150716,152318,153190,154815,156136,157148,159718,160568,162415,163417,164674,166066,167867,169598,170847,172307,173060,174971,175930,178256,179518,180431,182192,183086,184431,186467,188004,189001,190601,191630,192710,194664];

const Q=10n**24n;
function floor(a,b){if(b<=0n)throw Error("nonpositive divisor");return a>=0n?a/b:-((-a+b-1n)/b)}
const ceil=(a,b)=>-floor(-a,b);
const I=(a,b=1)=>[floor(BigInt(a)*Q,BigInt(b)),ceil(BigInt(a)*Q,BigInt(b))];
const add=([a,b],[c,d])=>[a+c,b+d],neg=([a,b])=>[-b,-a],sub=(x,y)=>add(x,neg(y));
const abs=([a,b])=>a>=0n?[a,b]:b<=0n?[-b,-a]:[0n,b>-a?b:-a];
function mul([a,b],[c,d]){const z=[a*c,a*d,b*c,b*d].sort((x,y)=>x<y?-1:x>y?1:0);return [floor(z[0],Q),ceil(z[3],Q)]}
function div(x,[a,b]){return mul(x,[floor(Q*Q,b),ceil(Q*Q,a)])}
function sq(x){const [a,b]=abs(x);return [floor(a*a,Q),ceil(b*b,Q)]}
function isqrt(z){if(z<0n)throw Error("negative square root");if(z<2n)return z;let x=1n<<BigInt(Math.ceil(z.toString(2).length/2));for(;;){let y=(x+z/x)/2n;if(y>=x)return x;x=y}}
function sqrt([a,b]){let l=isqrt(a*Q),h=isqrt(b*Q);return [l,h*h===b*Q?h:h+1n]}
function logSmall(x){const w=div(sub(x,I(1)),add(x,I(1)));if(w[0]<0n||w[1]>=Q/4n)throw Error("atanh domain");
  let t=w,sum=I(0),s=sq(w);for(let j=0;j<22;j++){sum=add(sum,div(t,I(2*j+1)));t=mul(t,s)}let y=mul(I(2),sum);return [y[0],y[1]+1n]}
function cos(x){let d=0;while(abs(x)[1]>Q){x=div(x,I(2));d++} const q=neg(sq(x));let term=I(1),sum=term;
  for(let j=1;j<=18;j++){term=div(mul(term,q),I((2*j-1)*2*j));sum=add(sum,term)}sum=[sum[0]-1n,sum[1]+1n];
  for(let i=0;i<d;i++)sum=sub(mul(I(2),sq(sum)),I(1));return sum}
function expLower(x){let term=I(1),s=term;for(let j=1;j<=28;j++){term=div(mul(term,x),I(j));s=add(s,term)}return s[0]}
const a=I(127,100),b=sq(I(113,100)),u=I(3,4);
const la=logSmall(a),lb=logSmall(b);
const r=div(I(1),mul(a,sqrt(a))),rs=[r,div(r,a),div(r,sq(a))];
const weight=(y,cs)=>{
  let den=I(1);for(let j of [3,5,7])den=mul(den,sqrt(add(sq(y),sq(I(j,2)))));
  let w=div(I(105,4),den);
  for(let p of rs) w=mul(w,div(sqrt(sub(add(I(1),sq(p)),mul(mul(I(2),p),cs))),sub(I(1),p)));
  return w;
};
let sum=I(0);
for(let n of ordinates){
 const y=[I(n,1000)[0],I(n+1,1000)[1]];
 const p=div(abs(add(cos(mul(lb,y)),u)),add(I(1),u));
 sum=add(sum,mul(weight(y,cos(mul(la,y))),p));
}
let C=I(105,8);for(let p of rs)C=mul(C,div(add(I(1),p),sub(I(1),p)));
const T=I(195),pi=I(314,100),e=I(2718,1000);
if(expLower(I(354,100))<=div(mul(I(3),T),mul(I(2),mul(pi,e)))[1])throw Error("first log bound");
if(expLower(I(528,100))<=T[1])throw Error("second log bound");
const T2=sq(T),T3=mul(T,T2);
const tail=mul(C,add(mul(div(I(3),pi),div(add(I(354,200),I(1,4)),T2)),div(sub(add(mul(I(3),I(528,100)),I(1)),I(2*ordinates.length)),T3)));
if(ordinates.length!==110||sum[1]>=I(451,1000)[0]||tail[1]>=I(16,1000)[0])throw Error("budget "+[sum,tail]);
return [sum,tail,add(sum,tail),C].map(([a,b])=>[Number(a)/Number(Q),Number(b)/Number(Q)]);

}
const report = replay();
console.log(JSON.stringify({
  lowInterval: report[0],
  analyticTailUpperBoundEstimate: report[1][1],
  totalUpperBoundEstimate: report[2][1],
  multiplierEnvelopeEstimate: report[3][1]
}));
