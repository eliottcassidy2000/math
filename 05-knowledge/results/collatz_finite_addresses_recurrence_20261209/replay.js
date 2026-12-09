"use strict";
const assert=(x,m)=>{if(!x)throw Error(m)};
const mod=(a,d)=>(a%d+d)%d;
function inv(a,b){let x=1n,y=0n,d=b;while(d){let q=a/d;[a,d]=[d,a-q*d];[x,y]=[y,x-q*y]}assert(a===1n,'unit');return mod(x,b)}
function affine(w){let P=1n,B=0n,D=1n;for(const p of w){if(p==='1'){P*=3n;B=3n*B+D}D*=2n}return [P,B,D]}
function replay(n,w){for(const b of w){assert(n%2n===BigInt(b),'word');n=b==='1'?(3n*n+1n)/2n:n/2n}return n}
let words=0,cycles=0;
for(let v=1;v<=8;v++)for(let k=0;k<2**v;k++){
 const V=k.toString(2).padStart(v,'0'),[P,C,D]=affine(V);
 for(const U of ["","0","11","10101"]){
  const [Pu,Cu,Du]=affine(U),u=U.length,L=3*v-1,q=1n<<BigInt(L+u);
  const xi=mod(C*inv(mod(D-P,q),q),q), r=mod((Du*xi-Cu)*inv(Pu,q),q)||q;
  const y=replay(r,U);
  replay(y,V.repeat(3).slice(0,L));
  const gap=(D-P)*y-C;
  assert(gap%(1n<<BigInt(L))===0n,'local affine defect');
  if(gap===0n){assert(replay(y,V)===y,'literal cycle');cycles++}
  else assert((r+1n)*(3n**BigInt(u+v))>=q,'finite address grows');
  if(U===''&&V==='110')assert(r===q-5n,'high branch');
  if(U===''&&V==='101')assert(r===q-7n&&replay(r,'10')<r,'cap control');
  words++;
 }
}
let collisions=0;
for(let n=2n;n<=500n;n++){
 let y=n;const vals=[];
 for(let j=0;j<100;j++){vals.push(y);y=y%2n?(3n*y+1n)/2n:y/2n}
 for(let L=3;L<=10;L++){
  const q=1n<<BigInt(L),first=new Map();
  for(const x of vals){const r=x%q;if(first.has(r)&&first.get(r)!==x){assert((x-first.get(r))%q===0n&& (x>=q||first.get(r)>=q),'block collision bound');collisions++}else first.set(r,x)}
 }
}
console.log(JSON.stringify({periodicCharts:words,exactPeriodicCharts:cycles,nonidenticalCongruentPairs:collisions}));