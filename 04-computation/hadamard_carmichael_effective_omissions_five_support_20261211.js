
const FER=[5,17,257,65537];
const gcd=(x,y)=>y?gcd(y,x%y):x;
const prime=p=>{if(p<2)return false;for(let j=2;j*j<=p;j++)if(p%j===0)return false;return true;};
function audit(abs,ex){
 const items=[...abs,...ex],pr=abs.map(z=>z[0]),n=pr.length;
 const maskOf=[];
 for(let m=0;m<16;m++){let j=0;while(j<4&&(m&(1<<j)))j++;let plus=[0];for(let i=0;i<4;i++)if(m&(1<<i))plus.push(...plus.map(g=>g+(2<<i)));maskOf.push([j,plus]);}
 const cap=Array(n).fill(1);let top=0;
 for(let [p,g,row] of items){
  if(!prime(p)||p-1!==(2**g)*row.reduce((a,v,i)=>a*pr[i]**v,1))throw Error("item "+p);
  top+=g;for(let i=0;i<n;i++)cap[i]+=row[i];
 }
 const sel=[];
 for(let f=0;f<1<<items.length;f++){
  const d=Array(n).fill(0);let g=0;
  for(let i=0;i<items.length;i++)if(f>>i&1){g+=items[i][1];for(let k=0;k<n;k++)d[k]+=items[i][2][k];}
  sel.push([f,g,d]);
 }
 const best=Array.from({length:5},()=>[1,1]);
 const a=Array(n).fill(0);
 function go(i){
  if(i<n){for(a[i]=0;a[i]<=cap[i];a[i]++)go(i+1);return;}
  const poly=new Uint16Array(top+1);
  outer:for(let [f,g,d] of sel){
    for(let j=0;j<n;j++)if(d[j]>a[j]||(d[j]<a[j]&&!(f>>j&1)))continue outer;
    poly[g]++;
  }
  for(let [j,sh] of maskOf){
   let C=new Uint16Array(top+32);
   for(let g=0;g<=top;g++)if(poly[g])for(let t of sh)C[g+t]+=poly[g];
   let L=0,prev=0;
   for(let g=0;g<C.length;g++){L+=C[g];let z=L+C[g];if(z*best[j][1]<prev*best[j][0])best[j]=[z,prev];prev=Math.max(prev,z);}
  }
 }
 go(0);
 return best.map(([a,b])=>{let d=gcd(a,b);return [a/d,b/d];});
}

const A=[[3,1,[0,0,0,0,0,0]],[7,1,[1,0,0,0,0,0]],
 [43,1,[1,1,0,0,0,0]],[1033,3,[1,0,1,0,0,0]],
 [13,2,[1,0,0,0,0,0]],[19,1,[2,0,0,0,0,0]]];
const P=[[79,1,[1,0,0,0,1,0]],[6199,1,[1,0,0,1,0,0]],
 [4903,1,[1,0,1,0,0,1]]];
const S=[[2,3],[4,5],[8,9],[16,17],[32,33]];
const assert=(a,b)=>{if(JSON.stringify(a)!==JSON.stringify(b))throw Error(JSON.stringify(a));};

const old=[...P,[457,3,[1,0,0,0,0,1]]];
const p127=[127,1,[2,1,0,0,0,0]];
const axs=[[79,1,[1,0,0,0,1,0]],[157,2,[1,0,0,0,1,0]]];
const bxs=[[6199,1,[1,0,0,1,0,0]],[24793,3,[1,0,0,1,0,0]]];
assert(audit(A,old),S);
for(const a of axs) for(const b of bxs)assert(audit(A,[a,b,p127]),S);
const early=[[3,1,[0,0,0]],[7,1,[1,0,0]],[43,1,[1,1,0]]];
assert(audit(early,[[13,2,[1,0,0]],[19,1,[2,0,0]],[37,2,[2,0,0]]]),S);
console.log("All six exact bank certificates pass.");
const extended=[...[37,73,127,1009,1033,1549,5419,10837,21673].map(p=>[13,19,p]),...[73,1009,1033,5419,10837,21673].map(p=>[13,127,p])];
function row(p){let t=p-1,g=0;while(!(t%2)){t/=2;g++;}const r=[3,7,43].map(q=>{let c=0;while(!(t%q)){t/=q;c++;}return c;});if(t!==1)throw Error(p);return [p,g,r];}
for(const bank of extended)assert(audit(early,bank.map(row)),S);
const banks=[...extended,[79,6199,4903,457],...[79,157].flatMap(a=>[6199,24793].map(b=>[a,b,127]))];
const keys=[...new Set(banks.flat())], idx=new Map(keys.map((p,i)=>[p,i]));
const masks=banks.map(b=>b.reduce((t,p)=>t|(1<<idx.get(p)),0));
let num=0n,den=keys.reduce((z,p)=>z*BigInt(p),1n),min=Infinity;
for(let x=0;x<1<<keys.length;x++)if(masks.every(m=>m&x)){
 let prod=1n,k=0;for(let i=0;i<keys.length;i++)if(x>>i&1)k++;else prod*=BigInt(keys[i]-1);
 num+=prod;min=Math.min(min,k);
}
if(min!==3||num*1000000n>=den*22n)throw Error([String(num),String(den),min]);
console.log({num:String(num),den:String(den),min});

const core2=[[3,1,[0,0]],[13,2,[1,0]]];
const terms2=[[7,1,[1,0]],[19,1,[2,0]]];
assert(audit(core2,terms2),S);
banks.push([7,19],[7,53]);assert(audit(core2,[[7,1,[1,0]],[53,2,[0,1]]]),S);
const a13=[[3,1,[0,0,0]],[7,1,[1,0,0]],[13,2,[1,0,0]]];
const a19=[[3,1,[0,0,0]],[7,1,[1,0,0]],[19,1,[2,0,0]]];
assert(audit(a13,[[19,1,[2,0,0]],[43,1,[1,1,0]],[1093,2,[1,1,1]]]),S);
assert(audit(a19,[[13,2,[1,0,0]],[29,2,[0,1,0]],[43,1,[1,1,0]]]),S);
banks.push([19,43,1093],[13,29,43]);
function pset(p){let x=p-1;const c=[p];for(let q=2;q*q<=x;q++)if(x%q===0){if(q!==2)c.push(q);while(!(x%q))x/=q;}if(x>2)c.push(x);return c;}
const es=[...new Set([3,...banks.flat().flatMap(pset)])].sort((a,b)=>a-b),ei=new Map(es.map((p,i)=>[p,i]));
const packed=banks.map(b=>b.map(p=>pset(p).reduce((t,q)=>t|(1<<ei.get(q)),0)));
let hitMin=Infinity, hit=[];
for(let x=0;x<1<<es.length;x++)if(x&(1<<ei.get(3)) && packed.every(b=>b.some(k=>(k&x)===k))){
 let y=es.filter((p,i)=>x>>i&1);if(y.length<hitMin){hitMin=y.length;hit=[];}if(y.length===hitMin)hit.push(y);
}
if(hitMin<6)throw Error(JSON.stringify(hit));console.log({es,hitMin,hit});
