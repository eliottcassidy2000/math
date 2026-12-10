// Exact Dirichlet-beta slab PSD and log-window obstruction.
"use strict";
const Q=10n**30n;
const need=(v,m)=>{if(!v)throw Error(m);};
function floor(a,b){if(b<=0n)throw Error("denominator");return a>=0n?a/b:-((-a+b-1n)/b);}
const ceil=(a,b)=>-floor(-a,b);
function I(a,b=1){return [floor(BigInt(a)*Q,BigInt(b)),ceil(BigInt(a)*Q,BigInt(b))];}
const add=([a,b],[c,d])=>[a+c,b+d],neg=([a,b])=>[-b,-a],sub=(a,b)=>add(a,neg(b));
function mul([a,b],[c,d]){const z=[a*c,a*d,b*c,b*d].sort((x,y)=>x<y?-1:x>y?1:0);return [floor(z[0],Q),ceil(z[3],Q)];}
function div(x,[a,b]){return mul(x,[floor(Q*Q,b),ceil(Q*Q,a)]);}
const pow=(a,n)=>{let z=I(1);while(n--)z=mul(z,a);return z;};
function rt(n){if(n===0n)return 0n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));for(;;){let y=(x+n/x)/2n;if(y>=x)return x;x=y;}}
function sqrt([a,b]){const l=rt(a*Q),u=rt(b*Q);return [l,u*u===b*Q?u:u+1n];}
function logNear(x){
 const w=div(sub(x,I(1)),add(x,I(1))),w2=pow(w,2);need(w[0]>=0n&&w[1]<I(1,2)[0],"log domain");
 let t=w,z=I(0);
 for(let k=0;k<115;k++){z=add(z,div(t,I(2*k+1)));t=mul(t,w2);}
 z=mul(I(2),z);
 // With w<1/2 the omitted real tail is <2^-228 < 1/Q.
 return [z[0],z[1]+1n];
}
const log2=logNear(I(2));
function log(x){
 let k=0;
 while(x[0]>=2n*Q){x=div(x,I(2));k++;}
 need(x[0]>=Q&&x[1]<3n*Q,"log normalization");
 return add(logNear(x),mul(I(k),log2));
}
function atanInv(q){
 const x=I(1,q), xx=neg(pow(x,2));
 let t=x,z=I(0);
 for(let k=0;k<50;k++){z=add(z,div(t,I(2*k+1)));t=mul(t,xx);}
 return [z[0]-1n,z[1]+1n];
}
const abs=([a,b])=>a>=0n?[a,b]:b<=0n?[-b,-a]:[0n,(-a>b?-a:b)];
function cos(x){
 let d=0;
 while(abs(x)[1]>Q){x=div(x,I(2));d++;}
 const y=neg(pow(x,2));let q=I(1),t=I(1);
 for(let j=1;j<=24;j++){t=div(mul(t,y),I((2*j-1)*2*j));q=add(q,t);}
 q=[q[0]-1n,q[1]+1n];
 for(let j=0;j<d;j++)q=sub(mul(I(2),pow(q,2)),I(1));
 return q;
}


const ticks=1000000000000;
const full=[8039737155681,11249206207772,15704619176721,18261997495693,20455770807742,24059414856493,26577868735774,28218164506233,30745040261382,33897388927259,35608412653938,37551796556364,39485207260929,42616379226157,44120572912072,46274118023513,47514104510117,50375138650636,52496749599060,54193843101551,55642558700216,57584056360449,60026857456715,62206078122282,63176992767339,65294925544083,66623134625532,69513022985979,70819798695547,72656149070696,74005428521004,75622406964030,78217481270926,79637975751907,81611987609471,82470252512221,84412286638293,86327646283014,88652617208539,89646402756841,91335610354433,92753464387119,94394358797163,96874252089785,98126454904241,99533489264058,101374963467900,102116361845064,104765375470164,106246061848876,107970316117138,109137603914491,110523351036813,112154771842199,114217148271564,115898142441843,117369750996605,118299418307897,120255182238494,121278841596507,123890490659809,125010783500604,126397312255835,128052677184236,128937236928623,130811369910238,133032449649300,133990862643415,135820891223149,136826373271550,138095359556468,139998280075504,141647847111848,143638477145126,144251663982588,145919629567446,147224230281956,148603136989263,150716489569812,152318529151590,153190716494260,154815216151925,156136480891007,157148381276594,159718252420750,160568314696625,162415075570967,163417951938298,164674326596558,166066252529275,167867728531281,169598284560816,170847483042399,172307630253830,173060233619416,174971359930670,175930081815384,178256167655476,179518833457921,180431386810030,182192116598912,183086900528491,184431819560808,186467254959950,188004432724510,189001067145020,190601924735043,191630396675494,192710197236518,194664864109038,196108458364150];
// Platt/LMFDB digits: https://www.lmfdb.org/L/download_zeros/1-3-3.2-r1-0-0
const m=8,L=5,z=[0,1,2,3,5,8,9,13].map(i=>full[i]);
const small=z.map(x=>Math.floor(x/10000000)),H=9740000;
need(2*(H+L*m)*10000000<195*ticks&&195*ticks<full.at(-1),"height coverage");
need(4*L*z.reduce((a,b)=>a+b,0)<2**53,"exact index arithmetic");
const hiOrds=["8039737155681466681","11249206207772935249","15704619176721625565","18261997495693127568","20455770807742492853","24059414856493450774","26577868735774585314","28218164506233386093","30745040261382495737","33897388927259419017","35608412653938634654","37551796556364627019","39485207260929350767","42616379226157567574","44120572912072202442","46274118023513140085","47514104510117322114","50375138650636265982","52496749599060753667","54193843101551913578","55642558700216221373","57584056360449183781","60026857456715902235","62206078122282136486","63176992767339108291","65294925544083712033","66623134625532930059","69513022985979995934","70819798695547149636","72656149070696664856","74005428521004189693","75622406964030709683","78217481270926609843","79637975751907802016","81611987609471446922","82470252512221957946","84412286638293409087","86327646283014147939","88652617208539390823","89646402756841700112","91335610354433082332","92753464387119158175","94394358797163377577","96874252089785308268","98126454904241912131","99533489264058605510","101374963467900018957","102116361845064920790","104765375470164518760","106246061848876376740","107970316117138102741","109137603914491757377","110523351036813351028","112154771842199969474","114217148271564252355","115898142441843139109","117369750996605359971","118299418307897605362","120255182238494447330","121278841596507372881","123890490659809631867","125010783500604025438","126397312255835030130","128052677184236142051","128937236928623780151","130811369910238557029","133032449649300534162","133990862643415321641","135820891223149538939","136826373271550017252","138095359556468882092","139998280075504511255","141647847111848760730","143638477145126742234","144251663982588466004","145919629567446783653","147224230281956715590","148603136989263800618","150716489569812798947","152318529151590303042","153190716494260005365","154815216151925169333","156136480891007221318","157148381276594473016","159718252420750466634","160568314696625827186","162415075570967196367","163417951938298530800","164674326596558228336","166066252529275645631","167867728531281197382","169598284560816616281","170847483042399128316","172307630253830302120","173060233619416215890","174971359930670042161","175930081815384251753","178256167655476025051","179518833457921559134","180431386810030894271","182192116598912084674","183086900528491181884","184431819560808526731","186467254959950407491","188004432724510677480","189001067145020892925","190601924735043669751","191630396675494737780","192710197236518362842","194664864109038926082","196108458364150639561"].map(BigInt);
const hiZ=[0,1,2,3,5,8,9,13].map(i=>hiOrds[i]);
const coarseToHi=new Map(full.slice(0,110).flatMap((v,i)=>[[v,[hiOrds[i],hiOrds[i]+1n]],[-v,[-hiOrds[i]-1n,-hiOrds[i]]]]));
coarseToHi.set(0,[0n,0n]);
function precise(codeA,codeB,t){
 let lo=0n,hi=0n;
 for(let j=7;j>=0;j--){
  const a=j<4?codeA:codeB;const d=BigInt(a%(4*L+1)-2*L);
  if(j<4)codeA=Math.floor(a/(4*L+1));else codeB=Math.floor(a/(4*L+1));
  const x=d*hiZ[j];lo+=x+(d<0n?d:0n);hi+=x+(d>0n?d:0n);
 }
 const [a,b]=coarseToHi.get(t);return lo<=b&&hi>=a;
}
// Meet in the middle: exclude zero coincidences and every non-axis zero difference.
function halfDiffs(base){
 const out=[];
 function go(j,s,rad,code){
  if(j===base+4){out.push([s,rad,code]);return;}
  for(let i=-2*L;i<=2*L;i++)go(j+1,s+i*z[j],rad+Math.abs(i),code*(4*L+1)+i+2*L);
 }
 go(base,0,0,0);return out.sort((x,y)=>x[0]-y[0]);
}
const left=halfDiffs(0),right=halfDiffs(4),rad=2*L*m+1;
let hit=0,fineReject=0;
for(const t of [0,...full.slice(0,110),...full.slice(0,110).map(x=>-x)]){
 let k=right.length-1;
 for(const [u,a,codeA] of left){
  while(k>=0&&u+right[k][0]>t+rad)k--;
  if(k<0)break;
  for(let j=k;j>=0&&u+right[j][0]>=t-rad;j--){
   const [v,b,codeB]=right[j];
   if(Math.abs(u+v-t)>a+b+1)continue;
   if(!precise(codeA,codeB,t)){fineReject++;continue;}
   need(t===0?a+b===0:a+b===1,"non-axis difference not separated");
   hit++;
  }
 }
}
need(hit===17,"expected origin and 16 signed axis differences");
// Exact slab Rayleigh correlations by polynomial prefix moments.
const W=[100n,97n,87n,71n,50n,26n];
const HH=BigInt(H)**2n;
function block(base,shift){
 const out=[];
 function go(j,s,w){
  if(j===base+4){out.push([s,w]);return;}
  for(let i=-L;i<=L;i++){
   if(j===shift&&i===L)continue;
   const h=W[Math.abs(i)],g=W[Math.abs(i+Number(j===shift))];
   go(j+1,s+i*small[j],w*h*g);
  }
 }
 go(base,0,1n);return out.sort((x,y)=>x[0]-y[0]);
}
const bin=[[1],[1,1],[1,2,1],[1,3,3,1],[1,4,6,4,1]].map(a=>a.map(BigInt));
function corr(shift){
 const X=block(0,shift),Y=block(4,shift),V=[Array(5).fill(0n)],K=[0n];
 for(const [t,w] of Y){
  let p=1n;V.push(V.at(-1).map((v,j)=>{const n=v+w*p;p*=BigInt(t);return n;}));K.push(K.at(-1)+1n);
 }
 const d=shift<0?0:small[shift],D=BigInt(d);
 const coeff=[HH*(HH-D*D),-2n*HH*D,D*D-2n*HH,2n*D,1n];
 let n=X.length,lo=Y.length,hi=Y.length, count=0n,res=0n;
 for(const [x,w] of X){
  while(lo>0&&x+Y[lo-1][0]>-H)lo--;
  while(hi>0&&x+Y[hi-1][0]>=H-d)hi--;
  if(lo>=hi)continue;
  count+=K[hi]-K[lo];
  const pow=[1n];for(let j=1;j<=4;j++)pow.push(pow[j-1]*BigInt(x));
  let z=0n;
  for(let j=0;j<=4;j++)if(coeff[j])for(let k=0;k<=j;k++)
   z+=coeff[j]*bin[j][k]*pow[j-k]*(V[hi][k]-V[lo][k]);
  res+=w*z;
 }
 return [res,count];
}
const [den,vertices]=corr(-1),numer=Array.from({length:m},(_,j)=>corr(j)[0]);
const coeff=[9585,-8773,-4184,9301,-5300,3956,-2204,174];
for(let j=0;j<m;j++)need(den*BigInt(Math.abs(coeff[j]))<10000n*numer[j],"coefficient dominated by correlation");
const g=z.map(v=>[I(v,ticks)[0],I(v+1,ticks)[1]]);
const c=coeff.map(v=>I(v,10000));
const T=div(log(I(216,100)),I(2)),N=2048;
need(T[1]<Q,"small half-window");
const curvature=g.reduce((v,x,i)=>add(v,mul(abs(c[i]),pow(x,2))),I(0));
need(curvature[1]<I(10000)[0],"curvature bound");
let point=Q;
for(let k=0;k<=N;k++){
 const t=mul(T,I(k,N)),v=g.reduce((v,x,i)=>add(v,mul(c[i],cos(mul(x,t)))),I(0));
 if(v[0]<point)point=v[0];
}
const lb=point-I(10000,8*N*N)[1];need(lb>I(252,1000)[1],"strict width margin");
console.log({vertices:Number(vertices),halfDifferenceSizes:[left.length,right.length],allowedMatches:hit,fineReject,weights:numer.map(n=>Number(n)/Number(den)),dualLower:Number(lb)/Number(Q)});