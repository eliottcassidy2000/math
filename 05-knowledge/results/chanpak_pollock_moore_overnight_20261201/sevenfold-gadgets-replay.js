
const eq=(x,y)=>{if(JSON.stringify(x)!==JSON.stringify(y))throw Error(JSON.stringify([x,y]));};
function H(a){let n=a.length,F=(1<<n)-1, d=new Int32Array(n*(F+1));
 for(let i=0;i<n;i++)d[(1<<i)*n+i]=1;
 for(let s=1;s<F;s++)for(let i=0;i<n;i++)if(d[s*n+i])for(let z=a[i]&~s;z;z&=z-1){let b=z&-z;d[(s|b)*n+31-Math.clz32(b)]+=d[s*n+i];}
 return d.slice(F*n).reduce((x,y)=>x+y,0);}
function flip(a,i,j){let b=a.slice();b[i]^=1<<j;b[j]^=1<<i;return b;}
function erase(a,q){return a.filter((_,i)=>i!==q).map(x=>(x&((1<<q)-1))|((x>>(q+1))<<q));}
function inflate(a,i,k){let Q=a.flatMap((_,j)=>j===i?Array(k).fill(j):[j]);return Q.map((u,j)=>Q.reduce((s,v,k)=>s+((u===v?j<k:a[u]>>v&1)?1<<k:0),0));}
function add(a,m){let n=a.length;return [...a.map((x,i)=>x+((m>>i&1)?0:1<<n)),m];}
function can(a){let n=a.length,F=(1<<n)-1,p=[],best=Infinity;
 const power=Array.from({length:n},()=>Array(n));let k=0;
 for(let i=0;i<n;i++)for(let j=i+2;j<n;j++)power[i][j]=2**k++;
 function go(s,m){if(m>=best)return;if(s===F){best=m;return;}
 let k=p.length;for(let z=(k?a[p[k-1]]:F)&~s;z;z&=z-1){
  let b=z&-z,v=31-Math.clz32(b),w=m;
  for(let j=0;j+1<k;j++)if(a[v]>>p[j]&1)w+=power[j][k];
  p.push(v);go(s|b,w);p.pop();}}
 go(0,0);return best;}
const skeleton=[
 [[130,452,473,499,483,455,385,256,1],7,true],
 [[66,452,489,499,487,451,384,257,1],4,false]
];
for(let [a,v,out] of skeleton){
 let b=erase(a,1), z=v-1;
 eq([H(a),H(b),H(inflate(a,v,2)),H(inflate(b,z,2))],[105,15,175,25]);
 eq(a.filter((m,i)=>i!==v&&(out?((a[v]>>i)&1):((m>>v)&1))).length,1);
}
const known=[[[210,36,249,243,226,193,130,2],1,2],[[210,124,249,241,224,193,128,2],1,7]];
for(const [a,i,j] of known)eq([H(a),H(flip(a,i,j))],[105,15]);
const classSizes=[],multiples={},hits=[];
let layer=new Map([[1,[[2,4,1],3]]]);
for(let n=3;n<=10;n++){
 classSizes.push(layer.size);let next=new Map();
 for(let [code,[a,h]] of layer){
   if(h%7===0){
    multiples[h]=(multiples[h]??0)+1;
    for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(H(flip(a,i,j))*7===h)hits.push([n,h,code]);
   }
   if(h===105)continue;
   for(let m=1;m<(1<<n)-1;m++){let b=add(a,m),z=H(b);if(z>105)continue;let c=can(b);
    if(next.has(c)&&next.get(c)[1]!==z)throw Error('canonical height');
    next.set(c,[b,z]);}
 }
 layer=next;
}
eq(classSizes,[1,1,6,35,228,168,48,0]);eq(Object.values(multiples),[2,8,2,16,29,18]);
eq(hits.map(row=>row.slice(0,2)),[[8,105],[8,105]]);
eq(hits.map(r=>r[2]).sort((a,b)=>a-b),known.map(([a])=>can(a)).sort((a,b)=>a-b));
console.log('Uniform gadget, two marks, and complete height-105 strong census passed.');
