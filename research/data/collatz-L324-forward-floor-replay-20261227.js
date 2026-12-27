// Independent forward L324 excursion-floor replay. Node.js, no dependencies.
// Usage: node replay.js + 83000000  /  node replay.js - 68500000
const sign=process.argv[2]==='-'?-1:1, L=Number(process.argv[3]||(sign===1?83000000:68500000)), MAX=550;
if(!Number.isSafeInteger(L)||L<4||L%2)throw Error('even finite cap required');
const dep=new Int16Array(L/2),sum=new Uint16Array(L/2);dep.fill(-1);dep[0]=0;
const minE=new Int32Array(MAX+1),ties=new Int32Array(MAX+1),witness=new Float64Array(MAX+1),unitX=new Float64Array(MAX+1),unitE=new Int32Array(MAX+1),unitMin=new Float64Array(MAX+1);
minE.fill(1e9);unitMin.fill(Infinity);
function better(x,e,y,f){if(!y)return true;return x*2**(f-e)>y;}
function gcd(a,b){while(b)[a,b]=[b,a%b];return a;}
const stats={hit:0,cycle:0,unknown:0,peak:0};let path=[],ks=[];
for(let seed=3;seed<L;seed+=2){
 let pos=(seed-1)/2;
 if(dep[pos]===-1){
  let x=seed,r=-1,E=0;path.length=0;ks.length=0;
  while(true){
   if(x<L){let d=dep[(x-1)/2];if(d!==-1){r=d;E=sum[(x-1)/2];break}}
   if(path.length>=MAX+100){r=-3;break}
   if(path.includes(x)){r=-2;break}
   stats.peak=Math.max(stats.peak,x);
   let y=3*x+sign,k=0;if(!Number.isSafeInteger(y)){r=-3;break}
   while(y%2===0){y/=2;k++}
   path.push(x);ks.push(k);x=y;
  }
  if(r>=0){for(let j=path.length-1;j>=0;j--){r++;E+=ks[j];if(r>=32768||E>=65536)throw Error('memo storage overflow');let v=path[j];if(v<L){dep[(v-1)/2]=r;sum[(v-1)/2]=E}}}
  else if(r===-2){for(let v of path)if(v<L)dep[(v-1)/2]=-2}
 }
 let r=dep[pos],E=sum[pos];
 if(r>=0){stats.hit++;if(r>MAX)throw Error('increase depth table');if(E<minE[r]){minE[r]=E;ties[r]=1;witness[r]=seed}else if(E===minE[r])ties[r]++;if(sign===-1&&seed%3){if(better(seed,E,unitX[r],unitE[r])){unitX[r]=seed;unitE[r]=E}unitMin[r]=Math.min(unitMin[r],seed)}}
 else if(r===-2)stats.cycle++;else stats.unknown++;
}
console.error(JSON.stringify(stats));if(stats.unknown)throw Error('unresolved seeds; not complete');
let Pn=1n,Pd=1n,cNum=3n*(BigInt(L)+1n),cDen=cNum-1n;
console.log('depth\tobserved_min_E\tties\twitness\tcertified\tseed_cap\tunit_max_ratio_seed\tunit_max_ratio_E\tunit_min_seed');
for(let r=1;r<=MAX;r++){
 let qr=3n**BigInt(r);
 if(minE[r]<1e9){
  let pow=1n<<BigInt(minE[r]),num,den,cap,cert;
  if(sign===1){num=pow;den=qr;cap=(num-1n)/den;cert=num<=(BigInt(L)+1n)*den;}
  else{num=qr*Pd+3n*pow*Pn;den=3n*qr*Pd;cap=num/den;cert=num<(BigInt(L)+1n)*den;}
  console.log([r,minE[r],ties[r],witness[r],cert?1:0,String(cap),unitX[r]||'',unitX[r]?unitE[r]:'',unitMin[r]===Infinity?'':unitMin[r]].join('\t'));
 }
 if(sign===-1){let nn=Pn*cNum,dd=Pd*cDen;if(unitX[r]){let sn=qr*BigInt(unitX[r]),sd=1n<<BigInt(unitE[r]);if(sn*dd>nn*sd){nn=sn;dd=sd}}let k=gcd(nn,dd);Pn=nn/k;Pd=dd/k;}
}
if(sign===-1)console.error('P_550 upper scaled decimal',String(Pn*1000000000000n/Pd));
