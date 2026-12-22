// Initial template and local h-cell search from Heraclitus (see note).
function hardFixtures(){const pc=x=>{let c=0;while(x){x&=x-1;c++}return c};
function perms(a){return a.length?a.flatMap((v,i)=>perms(a.filter((_,j)=>j!==i)).map(q=>[v,...q])):[[]]}
const lowOK=(a,b)=> (!(a&1)&&!(b&1))||((a&1)&&(b&1)&&a===b)||(((a^b)&1)!==0&&((a^b)&2)!==0&&!((a&1?b:a)===6&&(a&1?a:b)===1));
let cases=0,templates=0,hist={},maxExample=null,fixtures=[];
for(let p=0;p<16;p++){
 const abs=15^p,ss=Array.from({length:16},(_,x)=>x).filter(x=>(x&abs)===abs);
 for(let order of perms([1,2,4,8].filter(x=>p&x))){
  templates++;let P=0,edges=new Set();
  const add=(a,b)=>edges.add(16*a+b);
  for(let k=0;k<=order.length;k++){
   for(let a of ss){
    if(P&~a)add(a,a&~P);
    if(k<order.length){let t=order[k];if(!(a&t)){add(a,a&~P);add(a,(a&~P)|t)}}
   }
   if(k<order.length)P|=order[k];
  }
  let triples=[];
  for(let s of ss)for(let i=1;i<7;i++)triples.push([8*s+i-1,8*s+i,8*s+i+1]);
  for(let e of edges){let s=e>>4,t=e&15;triples.push([8*s+6,8*s+7,8*t],[8*s+7,8*t,8*t+1]);}
  for(let a=0;a<8;a++)for(let b=0;b<8;b++){
   let X=8*(abs|(p&5))+a,Y=8*(abs|(p&6))+b;
   if(X===Y||(!(p&3)&&X>Y)||!lowOK(a,b))continue;
   let h=Array(128).fill(0),pins=[];
   for(let s of ss)for(let i=0;i<8;i++){let j=8*s+i;h[j]=1;if(pc(p&~s)+pc(7^i)<=2){h[j]=Number((X&j)===X)^Number((Y&j)===Y);pins.push([j,h[j]])}}
   let change=true;while(change){change=false;for(let [l,c,r] of triples)if(h[c]&&!h[l]&&!h[r]){h[c]=0;change=true;}}
   if(pins.some(([i,v])=>h[i]!==v))throw Error('pin '+[p,order,a,b]);
   if(!(a&1)&&!(b&1)){cases++;hist[2]=(hist[2]||0)+1;continue}
   const pinned=new Map(pins),allowed=ss.flatMap(s=>Array.from({length:8},(_,i)=>8*s+i)).filter(j=>!pinned.has(j));
   function transform(h){let f=h.slice();for(let bit of [1,2,4,8,16,32,64]){if(bit>=8&&!(p&(bit/8)))continue;for(let j=0;j<128;j++)if((j&bit)&&((j>>3&abs)===abs))f[j]^=f[j^bit]}return f}
   const weight=h=>transform(h).reduce((a,b)=>a+b,0);
   let best=weight(h);
   for(let iter=0;iter<12&&best>10;iter++){
    let bestH=null;
    for(let i of allowed){
      let w=h.slice();w[i]^=1;
      let change=true;while(change){change=false;for(let [l,c,r] of triples)if(w[c]&&!w[l]&&!w[r]){w[c]=0;change=true}}
      if(pins.some(([j,v])=>w[j]!==v))continue;
      let z=weight(w);
      if(z<best){best=z;bestH=w;}
    }
    if(!bestH)break;
    h=bestH;
   }
   let f=h.slice();
   for(let bit of [1,2,4,8,16,32,64]){if(bit>=8&&!(p&(bit/8)))continue;for(let j=0;j<128;j++)if((j&bit)&&((j>>3&abs)===abs))f[j]^=f[j^bit]}
   let w=f.reduce((x,y)=>x+y,0);
   if(w>10) fixtures.push({p,order,a,b,X,Y,f:f.map((v,i)=>v?i:null).filter(x=>x!==null),w,pins,triples});
   cases++;hist[w]=(hist[w]||0)+1;
   if(!maxExample||w>maxExample.w)maxExample={p,order,a,b,w,f:f.map((v,i)=>v?i:null).filter(x=>x!==null)};
  }
 }
}
if(templates!==65||cases!==2105)throw Error('census'); return {templates,cases,hist,maxExample,fixtures};
}
function flatRepair(fix,maxNodes=200){
 const {p,triples}=fix,abs=15^p,allowed=Array.from({length:128},(_,i)=>i).filter(i=>(i>>3&abs)===abs);const bit=i=>1n<<BigInt(i);
 const zz=Array(128).fill(0n);
 for(let i of allowed)for(let j of allowed)if((i&j)===i)zz[i]|=bit(j);
 const TS=triples.map(([l,c,r])=>[bit(c),bit(l)|bit(r)]);
 const zeta=f=>f.reduce((s,x)=>s^zz[x],0n);
 const valid=h=>TS.every(([c,lr])=>!(h&c)||(h&lr));
 const start=fix.f.reduce((s,x)=>s|bit(x),0n);let q=[{M:start,f:fix.f,H:zeta(fix.f)}],seen=new Set([start]),best=q[0];
 function update(M,f,H){if(!valid(H))return false;if(f.length<best.f.length)best={M,f,H};if(f.length<=10)return true;if(!seen.has(M)&&f.length<=fix.w){seen.add(M);q.push({M,f,H})}return false}
 for(let k=0;k<q.length&&k<maxNodes;k++){let {M,f,H}=q[k];let tested=new Set();
 for(let a=0;a<f.length;a++)for(let b=a+1;b<f.length;b++)for(let c=b+1;c<f.length;c++)for(let d=c+1;d<f.length;d++){
 let x=f[a],y=f[b]^x,z=f[c]^x,w=f[d]^x;if(w===(y^z))continue; // need parentheses
 let F=[x,x^y,x^z,x^w,x^y^z,x^y^w,x^z^w,x^y^z^w],fm=F.reduce((s,v)=>s|bit(v),0n);
 if(tested.has(fm))continue;tested.add(fm);if(new Set(F).size!==8)continue;
 let overlap=F.filter(v=>(M&bit(v))!==0n).length;if(overlap<4)continue;
 let N=M^fm,g=f.filter(v=>!(fm&bit(v))).concat(F.filter(v=>!(M&bit(v))));
 if(update(N,g,H^zeta(F)))return {f:best.f,nodes:k+1};
 }
 }
 return{f:best.f,nodes:Math.min(q.length,maxNodes)}
}
function seamStates(){
const ts=[1,2,4,8],bit=(a,b)=>1n<<BigInt(16*a+b);
const key=(s,e)=>s+":"+e;
function entries(e){let a=[];for(let i=0;i<256;i++)if(e>>BigInt(i)&1n)a.push([i>>4,i&15]);return a}
const q=[{s:0,e:0n,w:[]}],seen=new Set([key(0,0n)]);
for(let i=0;i<q.length;i++){let {s,e,w}=q[i],es=entries(e);for(let t of ts){let z=e,ns=s|t;if(s&t){for(let [a,b]of es)z|=bit(a&~t,b&~t);z|=bit(s&~t,0)}else{for(let [a,b]of es)z|=bit(a|t,b|t);z|=bit(s,t)}let K=key(ns,z);if(!seen.has(K)){seen.add(K);q.push({s:ns,e:z,w:[...w,t]})}}}
let maximal=q.filter(x=>!q.some(y=>x.s===y.s&&x.e!==y.e&&(x.e&y.e)===x.e));return{states:q.map(x=>({...x,e:String(x.e)})),maximal:maximal.map(x=>({...x,e:String(x.e)}))}}

const F=hardFixtures(),hist={...F.hist}; let nodes=0,max=0;
for(const x of F.fixtures){
 const r=flatRepair(x,40),f=r.f, h=Array(128).fill(0);
 for(let j=0;j<128;j++)if((j>>3&(15^x.p))===(15^x.p))for(let v of f)if((v&j)===v)h[j]^=1;
 if(x.pins.some(([j,v])=>h[j]!==v)||x.triples.some(([l,c,r])=>h[c]&&!h[l]&&!h[r])||f.length!==10)throw Error("bad repair");
 hist[x.w]--;hist[f.length]=(hist[f.length]||0)+1;nodes+=r.nodes;max=Math.max(max,r.nodes);
}
console.log({templates:F.templates,cases:F.cases,hard:F.fixtures.length,hist,nodes,max});
const G=seamStates();
for(const x of G.maximal){
 const p=x.s,order=[...new Set(x.w)],ss=Array.from({length:16},(_,n)=>n).filter(a=>(a&~p)===0);
 let P=0,E=0n;const add=(a,b)=>{E|=1n<<BigInt(16*a+b)};
 for(let k=0;k<=order.length;k++){for(let a of ss){if(P&~a)add(a,a&~P);if(k<order.length){let t=order[k];if(!(a&t)){add(a,a&~P);add(a,(a&~P)|t)}}}if(k<order.length)P|=order[k];}
 if(E!==BigInt(x.e))throw Error("graph is not maximal");
}
console.log({states:G.states.length,maximal:G.maximal.length,longestShortestWord:Math.max(...G.maximal.map(x=>x.w.length))});
