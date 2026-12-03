const O=x=>(2n*x*x*x+x)/3n;
const U=235680479880128444n,L=11580n,V=26968026561990563371501905n;
const initialA=3672058452829n;
const floorO=n=>{if(n<0n)return -1n;let k=BigInt(Math.floor(Math.cbrt(1.5*Number(n))));while(O(k)>n)k--;while(O(k+1n)<=n)k++;return k;};
function cover(a,kMax,maxPieces){
  let x=O(a)+V+1n, y=O(a+1n)+309n, used=0, depth=0;
  if(x>y)return {used,depth};
  while(x<=y && used<maxPieces){
    let end=x-1n, chosen=0;
    for(let k=0;k<=kMax;k++){
      const A=O(a-BigInt(k)), b=floorO(x-A-L);
      if(b<0n)continue;
      const s=A+O(b), last=s+U;
      if(last>end){end=last;chosen=k;}
      if(last>=y)break;
    }
    if(end<x) return null;
    used++;depth=Math.max(depth,chosen);x=end+1n;
  }
  return x>y?{used,depth}:null;
}

function quick(a,kMax,maxPieces){
  const oa=O(a), v=Number(a), VV=2*v*v;
  const limit=O(a+1n)-oa+309n;
  let x=V+1n, used=0,depth=0;
  const gaps=Array.from({length:kMax+1},(_,d)=>d*(VV-2*v*d)+(2*d*d*d+d)/3);
  while(x<=limit&&used<maxPieces){
    const xf=Number(x), lf=Number(limit), Uf=Number(U);
    let best=xf,bestd=-1,bestb=-1;
    for(let d=0;d<=kMax;d++){
      const arg=xf+gaps[d]-1e13;
      if(arg<0)continue;
      const b=Math.floor(Math.cbrt(1.5*arg));
      const end=(2*b*b*b+b)/3-gaps[d]+Uf;
      if(end>best){best=end;bestd=d;bestb=b;if(best>=lf+1e13)break;}
    }
    if(bestd<0)return cover(a,kMax,maxPieces);
    const A=O(a-BigInt(bestd))-oa;
    const b=floorO(x-A-L);
    const s=A+O(b), last=s+U;
    if(!(b>=0n&&s+L<=x&&last>=x))return cover(a,kMax,maxPieces);
    x=last+1n;used++;depth=Math.max(depth,bestd);
  }
  return x>limit?{used,depth}:null;
}
const assert=require("node:assert/strict");
const K=255;
const total=Number(process.argv[2]||200000);
let a=initialA,count=0,deep=0,most=0;
for(let n=0;n<total;n++,a++){
  const r=quick(a,K,100);assert.ok(r,"uncovered seam at "+a);
  count+=r.used;deep=Math.max(deep,r.depth);most=Math.max(most,r.used);
}
console.log("Covered to",String(O(a)+V),"anchors",total,"strips",count,"deepest",deep,"max per seam",most);
const bank=[[7,31,87,143],[13,40,148,228],[17,149,609,126],[19,105,446,124],[29,7,34,682],[37,172,896,154],[41,56,300,175],[47,101,561,297],[53,22,126,281],[59,34,200,406],[71,67,412,122],[89,143,926,134],[101,155,1032,176],[103,51,341,348],[107,85,573,162],[109,125,846,174],[113,289,1971,127],[127,175,1223,202],[137,143,1015,216],[149,105,758,316],[151,21,152,616],[157,68,496,117],[163,23,169,193],[167,47,347,118],[191,123,932,169],[197,119,907,166],[199,22,168,697],[211,43,332,551],[223,5,39,889],[227,167,1307,120],[229,87,682,373],[233,125,983,172],[239,40,316,116],[257,4,32,178],[271,49,396,159],[277,9,73,169],[281,30,244,122],[283,7,57,318],[307,168,1388,126],[317,52,432,119],[331,54,452,234],[337,53,445,200],[347,57,481,360],[373,70,598,328],[389,63,542,141],[397,98,846,120],[401,68,588,148],[409,3,26,144],[431,16,140,162],[439,36,316,372],[457,73,645,127],[461,33,292,878],[467,30,266,218],[479,135,1202,167],[487,55,491,144],[491,132,1180,164],[503,77,691,134],[509,115,1034,160],[521,160,1444,180],[547,42,382,600],[557,33,301,378]];
let n=1n,d=1n;
for(const [p,x,y,k] of bank){
 assert.ok(p>=7); for(let e=2;e*e<=p;e++)assert.notEqual(p%e,0);
 const a=BigInt(p)**BigInt(x),b=2n**BigInt(y);
 assert.ok(a>b&&73519n*a**3n<79047n*b**3n&&a%5n===b%5n);
 assert.ok(a**BigInt(k)>16n*b**BigInt(k)); 
 assert.ok(5625200>120+21*(y*k+4));
 const I=new Set();
 for(let t=0;t<p;t++)if((6*t*t+1)%p!==0)I.add(O(BigInt(t))%BigInt(p));
 n*=BigInt(p-I.size); d*=BigInt(p);
}
assert.equal(bank.length,61);
assert.ok(n*10n**29n<d);
console.log("61-prime missed proportion < 10^-29");
