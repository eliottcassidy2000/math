// Cap-14 mode-2 exact tap and conflict graph replay. Run with Node.js.
const P=[];
for(let p=2;p<=1100;p++) if(!P.some(q=>q*q<=p&&p%q===0))P.push(p);
function shapes(){
 const ps=P.filter(p=>3<=p&&p<=89), full=ps.map(p=>(1n<<BigInt(p))-1n);
 const bits=ps.map(p=>Array.from({length:p},(_,i)=>1n<<BigInt(i)));
 const mask=ps.map(()=>1n), word=[0], count=[], out={56:[],57:[],58:[],59:[],60:[]};
 let nodes=0;
 function go(s,last){
  nodes++; const n=word.length;count[n]=(count[n]??0)+1;if(out[n])out[n].push(word.slice());
  if(n>=89)return;
  outer:for(let d=2;d<=14;d+=2){if(last!==null&&Math.abs(d-last)%3!==2)continue;const a=s+d,undo=[];
   for(let j=0;j<ps.length;j++){
    const u=mask[j]|bits[j][a%ps[j]];
    if(u===full[j]){for(let [k,v] of undo)mask[k]=v;continue outer;}
    if(u!==mask[j]){undo.push([j,mask[j]]);mask[j]=u;}
   }
   word.push(a);go(a,d);word.pop();for(let [j,v] of undo)mask[j]=v;
  }
 }
 go(0,null);
 if(nodes!==3051626||out[59].length!==18||out[60].length!==2||count.length!==61)throw Error("shape census");
 return out;
}



const S=shapes(), expected={
56:[[43,0,65,6,6,3,3],[43,1,65,6,6,3,3]],
57:[[42,1,25,4,4,3,3],[42,3,25,4,4,3,3],[43,0,27,5,5,3,3],[43,1,26,4,5,3,3],[43,2,26,4,5,3,3],[43,3,27,5,5,3,3],[44,1,24,3,4,3,3]],
58:[[42,3,17,4,5,3,3],[42,5,17,4,5,3,3],[44,3,20,3,4,3,3]]};
const check=(a,b)=>{if(JSON.stringify(a)!==JSON.stringify(b))throw Error(JSON.stringify([a,b]));};
for(const n of [56,57,58]){
 const G=S[n].map(w=>w.slice(1).map((d,i)=>d-w[i])), k={56:11,57:10,58:7}[n], colors=n===56?3:2;
 let W=G.map(g=>g.map(x=>x>>1&1));const got=[];
 for(let d=0;W[0].length>=k;d++,W=W.map(row=>row.slice(1).map((x,i)=>x^row[i]))){
  for(let j=0;j+k<=W[0].length;j++){
   const F=new Map;W.forEach((r,i)=>{const z=r.slice(j,j+k).join('');if(!F.has(z))F.set(z,[]);F.get(z).push(i);});
   const fs=[...F.values()];if(fs.some(f=>f.length>colors))continue;
   const E=fs.flatMap(f=>f.flatMap((a,i)=>f.slice(i+1).map(b=>[a,b])));
   const out=[d,j,E.length];
   for(const second of [true,false]){
    const X=G.map(g=>g.map(x=>second?(x>>2&1):x));
    const L=G[0].length, A=(1n<<BigInt(E.length))-1n;
    const C=Array.from({length:L},(_,i)=>E.reduce((z,[a,b],e)=>z|(X[a][i]===X[b][i]?0n:1n<<BigInt(e)),0n));
    const D=E.map((_,e)=>C.flatMap((v,i)=>(v>>BigInt(e)&1n)?[i]:[]));
    let any,good,triangles=[];
    function color(t){
     const adj=new Map;for(const [a,b] of E){const x=t.map(i=>X[a][i]).join(','),y=t.map(i=>X[b][i]).join(',');if(x===y)return null;
      if(!adj.has(x))adj.set(x,new Set);if(!adj.has(y))adj.set(y,new Set);adj.get(x).add(y);adj.get(y).add(x);}
     const cols=new Map,V=[...adj.keys()].sort((x,y)=>adj.get(y).size-adj.get(x).size);
     function g(i){if(i===V.length)return true;const x=V[i];for(let v=0;v<colors;v++)if([...adj.get(x)].every(y=>cols.get(y)!==v)){cols.set(x,v);if(g(i+1))return true;cols.delete(x);}return false;}
     if(g(0))return [...cols];
     if(n===57&&d===44&&j===1&&second&&t.length===3)for(const x of V)for(const y of adj.get(x))for(const z of adj.get(y))if(adj.get(z).has(x)){triangles.push([t,[x,y,z]]);return null;}
     return null;
    }
    for(let size=0;size<=6&&!good;size++){
     const seen=new Set;
     function rec(mask,t){
      const key=t.join();if(seen.has(key))return;seen.add(key);
      if(mask===A){
       any??=t;const c=color(t);if(c){good=[t,c];return;}
       // Supersets of an uncolorable cover can become colorable.
       if(t.length<size)for(let p=0;p<L&&!good;p++)if(!t.includes(p))rec(mask,[...t,p].sort((a,b)=>a-b));return;
      }
      if(t.length===size)return;
      let e=-1;for(let i=0;i<E.length;i++)if(!(mask>>BigInt(i)&1n)&&(e<0||D[i].length<D[e].length))e=i;
      for(const p of D[e]){rec(mask|C[p],[...t,p].sort((a,b)=>a-b));if(good)return;}
     }
     rec(0n,[]);
    }
    out.push(any?.length,good?.[0]?.length);
    if((d==={56:43,57:44,58:44}[n])&&(j==={56:0,57:1,58:3}[n]))console.log(n,d,j,second,any,good?.[0],triangles);
   }
   got.push(out);
  }
 }
 check(got,expected[n]);console.log(n,got);
}

const SH=shapes(), polynomials={"57":{"taps":[0,11,48,55],"best":[3,5],"ans":[1,2,6,7,12]},"58":{"taps":[1,14,19,55],"best":[2,5],"ans":[1,6,8,9,12]}};
for(const [n,k,d,j] of [[57,10,44,1],[58,7,44,3]]){
 const {taps,ans}=polynomials[n], S=SH[n], K=new Set;
 for(const s of S){
  const gaps=s.slice(1).map((v,i)=>v-s[i]);let b=gaps.map(g=>g>>1&1);
  for(let t=0;t<d;t++)b=b.slice(1).map((x,i)=>x^b[i]);
  const x=taps.reduce((z,i)=>2*z+(gaps[i]>>2&1),0);
  const y=ans.reduce((z,m)=>z^Number((x&m)===m),0);
  K.add(b.slice(j,j+k).join('')+y);
 }
 check(K.size,S.length);
}
