"use strict";

function grp(parts){let R=[1];for(let i=0;i<parts.length;i++)R.push(R[i]*parts[i]);let n=R.at(-1);
 const add=(x,y)=>parts.reduce((s,d,i)=>s+R[i]*((Math.floor(x/R[i])%d+Math.floor(y/R[i])%d)%d),0);return {n,add};}
function restricted(parts,m,k=2){const {n,add}=grp(parts),out=[];
 function ok(B){const seen=new Set();let good=true;
 function sum(i,left,v){if(!good)return;if(!left){if(!v||seen.has(v))good=false;else seen.add(v);return;}
 for(let j=i;j+left<=m;j++)sum(j+1,left-1,add(v,B[j]));}sum(0,k,0);return good&&seen.size===n-1;}
 function f(B,i){if(B.length===m){if(ok(B))out.push(B);return;}for(let j=i;j+m-B.length<=n;j++)f([...B,j],j+1);}
 f([],0);return {n,count:out.length,first:out[0]??null};}

function searchCRT(q, residues, candidates, opts={}){
  const m=residues.length,ans=[],B=[],seen=new Uint8Array(q),nodes=Array(m+1).fill(0);
  function rec(i){
   nodes[i]++;
   if(i===m){ans.push(B.slice());return;}
   for(const t of candidates[i]){
    const put=[];let ok=true;
    fail:for(let a=0;a<i;a++)for(let b=a+1;b<i;b++){const h=(B[a]+B[b]+t)%q;
      if(!h||seen[h]){ok=false;break fail;}
      seen[h]=1;put.push(h);
    }
    if(ok){B.push(t);rec(i+1);B.pop();}
    for(const h of put)seen[h]=0;
   }
  }
  rec(0);return {q,m,nodes,count:ans.length,examples:ans.slice(0,4)};
}
function abelianTripleSearch(){
 const P=[0,1,2,4,8,9,13,15,16],Q=Array.from({length:10},(_,i)=>i+1);
 const r=searchCRT(85,P,P.map(z=>Array.from({length:5},(_,i)=>z+17*i)));
 const s=searchCRT(121,Q,Q.map(z=>z===1?[1]:Array.from({length:11},(_,i)=>z+11*i)));
 return [r,s];
}

function recovery(){
 const M=new Map();
 function rec(B,i){if(B.length===5){let T=[];for(let a=0;a<5;a++)for(let b=a+1;b<5;b++)T.push((B[a]+B[b])%11);let k=T.sort((a,b)=>a-b).join(',');const V=M.get(k)||[];V.push(B);M.set(k,V);return;}
 for(let j=i;j+5-B.length<=11;j++)rec([...B,j],j+1);
 }
 rec([],0);
 const streams=[...M.values()].filter(x=>x.length>1);
 const R=[1,3,4,5,9];
 if(streams.length!==11||streams.some(x=>x.length!==2))throw Error('ambiguity count');
 for(const C of streams){let a=C[0],c=9*a.reduce((x,y)=>x+y,0)%11;let fast=[1,10].map(sign=>R.map(x=>(c+sign*x)%11).sort((a,b)=>a-b).join(',')).sort().join(';');
 if(fast!==C.map(x=>x.join(',')).sort().join(';'))throw Error('excepted fibre');}
 return {pairHistograms:M.size,ambiguous:streams.length};
}
function chartFibre(){
 const R=[1,3,4,5,9],f=(t)=>R.flatMap((a,i)=>R.slice(i+1).flatMap(b=>R.filter(c=>c!==a&&c!==b&&(a+b-c+11)%11===t).map(c=>[[a,b],c])));
 let J=Array.from({length:11},(_,t)=>f(t).length);
 const F=f(0);if(F.length!==5||F.some(([P,c])=>[3*c%11,9*c%11].sort((a,b)=>a-b).join()!==P.join()))throw Error('the five-clock');
 return {signedFibreSizes:J,saturated:F};
}

function coeff(m,k){return (m*m-m*(2**k+1))/2+3**(k-1);}
function zeroes(m,p){return Array.from({length:m},(_,i)=>i+1).filter(k=>coeff(m,k)%p===0);}
const checks=[[9,17],[10,11],[12,17],[13,41],[14,73]].map(([m,p])=>[m,p,zeroes(m,p)]);
if(JSON.stringify(checks)!=='[[9,17,[8]],[10,11,[10]],[12,17,[]],[13,41,[]],[14,73,[]]]')throw Error('projection moments');
const groups=[[16],[8,2],[4,4],[4,2,2],[2,2,2,2]].map(g=>[g,restricted(g,6)]);
if(groups.map(([,x])=>x.count).join()!=='0,0,16,32,448')throw Error('2-sum groups');
const lift=abelianTripleSearch();if(lift.some(g=>g.count))throw Error('triple lift');
const low=[[5,4],[11,5]].map(([q,m])=>restricted([q],m,3));if(low.map(x=>x.count).join()!=='1,2')throw Error('low triple counts');
function checkChar11(){
 const s=Array.from({length:4},(_,i)=>i+1).map(k=>(5-2**(k-1)+110)%11);
 const C=[(-7*(5-2**6)-210)%11,(8*(5-2**7)+840)%11,(-9*(5-2**8)-2520)%11].map(x=>(x+11)%11);
 if(s.some(x=>!x)||C.join()!=='5,10,3')throw Error('quintic');
 return C;
}

function max56(parts){
 const {n,add}=grp(parts),T=Array.from({length:n},(_,a)=>Array.from({length:n},(_,b)=>add(a,b)));
 function bit(candidate,B,lo,hi){
  for(const x of B){const s=T[x][candidate];
  if(s<32){const b=1<<s;if(lo&b)return;lo|=b;}
  else{const b=1<<(s-32);if(hi&b)return;hi|=b;}}
  return [lo,hi];
 }
 function solve(m){let B=[0],nodes=0;
  function rec(cand,lo,hi){nodes++;
   if(B.length===m)return B.slice();
   for(let j=0;j<=cand.length-m+B.length;j++){
    const a=cand[j],z=bit(a,B,lo,hi);
    if(!z)continue;
    B.push(a);const C=cand.slice(j+1).filter(x=>bit(x,B,z[0],z[1]));
    const w=rec(C,z[0],z[1]);if(w)return w;B.pop();
   }return null;
  }
  const one=rec(Array.from({length:n-1},(_,i)=>i+1),0,0);return {m,nodes,one};
 }
 let u=parts.reduce((a,b)=>a*(b%2?1:2),1),m=1;while((m+1)*m<=n+2*(m+1)+u-2)m++;const r=solve(m);if(!r.one)throw Error('bound not attained');return {parts,n,u,upper:m,...r};
}

const capacities=[[50],[10,5],[56],[28,2],[14,2,2],[57],[65]].map(max56);
if(capacities.map(x=>x.upper).join()!=='8,8,9,9,9,9,9')throw Error('capacity witnesses');
console.log(JSON.stringify({groups,checks,lift,low,capacities,quintic:checkChar11(),recovery:recovery(),five:chartFibre()},null,2));
