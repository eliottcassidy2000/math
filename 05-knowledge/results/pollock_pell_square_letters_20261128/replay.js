
function square(n,roots=null){
 let e=[];
 for(let i=1;i<=n;i++)for(let j=i+1;j<=n;j++){let k=Math.sqrt(i+j);if(Number.isInteger(k)&&(!roots||roots.includes(k)))e.push([i,j]);}
 return e;
}
function core(m){
 let E=m.slice();
 for(;;){
  let adj=new Map();
  for(let [u,v] of E){(adj.get(u)??adj.set(u,[]).get(u)).push(v);(adj.get(v)??adj.set(v,[]).get(v)).push(u);}
  let key=[...adj.keys()].find(x=>adj.get(x).length<=2);
  if(key===undefined)return E;
  let a=adj.get(key);
  E=E.filter(e=>!e.includes(key));
  if(a.length===2&&!E.some(e=>e.includes(a[0])&&e.includes(a[1])))E.push(a);
 }
}
function rot(m){
 if(!m.length)return [true,[]];
 let A=new Map();
 m.forEach(([u,v],i)=>{(A.get(u)??A.set(u,[]).get(u)).push(2*i);(A.get(v)??A.set(v,[]).get(v)).push(2*i+1)});
 let v=[...A], fix=new Set(), k=0;
 for(let [u] of v)if(!fix.has(u)){
  const q=[u];fix.add(u);k++;
  for(let x of q)for(let d of A.get(x)){let y=m[d>>1][1-(d&1)];if(!fix.has(y)){fix.add(y);q.push(y);}}
 }
 const want=2*k+m.length-v.length,P=new Int16Array(2*m.length),C=[];
 function face(){
  let z=0, seen=new Uint8Array(2*m.length);
  for(let i=0;i<seen.length;i++)if(!seen[i]){z++;let t=i;do{seen[t]=1;t=P[t^1];}while(t!==i);}
  return z;
 }
 function go(j){
  if(j===v.length)return face()===want;
  const a=v[j][1];
  function perm(i){
   if(i===a.length){for(let k=0;k<a.length;k++)P[a[k]]=a[(k+1)%a.length];if(go(j+1)){C.push([v[j][0],a.map(d=>m[d>>1][1-(d&1)])]);return true}return false}
   for(let t=i;t<a.length;t++){[a[i],a[t]]=[a[t],a[i]];if(perm(i+1))return true;[a[i],a[t]]=[a[t],a[i]];}return false;
  }
  return perm(1);
 }
 return [go(0),C.reverse()];
}
function witness(E){
 let K=E.slice();
 for(let i=K.length-1;i>=0;i--){let T=K.slice(0,i).concat(K.slice(i+1));if(!rot(core(T))[0])K=T;}
 return K;
}

function K5(E) {
 let A=new Map();for(let [a,b] of E){(A.get(a)??A.set(a,[]).get(a)).push(b);(A.get(b)??A.set(b,[]).get(b)).push(a);}
 let elig=[...A].filter(([x,a])=>a.length>=4).map(([x])=>x);
 function tryB(B){
  let paths=[];
  for(let i=0;i<5;i++)for(let j=i+1;j<5;j++){
    let s=B[i],t=B[j],F=[];
    function dfs(p,x,mask){
      for(let y of A.get(x)){
       if(y===t){F.push([mask,[...p,y]]);continue}
       const b=1n<<BigInt(y);
       if(!B.includes(y)&&!(mask&b))dfs([...p,y],y,mask|b);
      }
    }
    dfs([s],s,0n);if(!F.length)return null;
    F.sort((a,b)=>a[1].length-b[1].length); paths.push(F);
  }
  const out=[];
  function take(K,mask){
   if(!K.length)return true;
   let opts=K.map(a=>a.filter(([p])=>!(mask&p)));
   let u=opts.reduce((z,a,i)=>a.length<opts[z].length?i:z,0);
   for(let [m,P] of opts[u]){out.push(P);if(take(opts.filter((_,i)=>i!==u),mask|m))return true;out.pop()}
   return false;
  }
  return take(paths,0n)?out:null;
 }
 function choose(j,B){if(B.length===5)return tryB(B);for(let i=j;i<=elig.length-5+B.length;i++){let r=choose(i+1,[...B,elig[i]]);if(r)return r;}return null;}
 return choose(0,[]);
}

const yes=(b,msg)=>{if(!b)throw Error(msg)};
function check(paths,E,parts){
 const b=parts.flat(), used=new Set(), seen=new Set();
 const norm=(x,y)=>[Math.min(x,y),Math.max(x,y)].join(',');
 const allowed=new Set(E.map(([x,y])=>norm(x,y)));
 const target=new Set();
 for(let i=0;i<b.length;i++)for(let j=i+1;j<b.length;j++)
 if(parts.length===1||parts[0].includes(b[i])!==parts[0].includes(b[j]))target.add(norm(b[i],b[j]));
 for(let p of paths){
   const q=norm(p[0],p.at(-1));yes(target.has(q)&&!seen.has(q),'branch endpoints');seen.add(q);
   for(let v of p.slice(1,-1)){yes(!used.has(v)&&!b.includes(v),'route disjoint');used.add(v);}
   for(let i=1;i<p.length;i++)yes(allowed.has(norm(p[i-1],p[i])),'edge');
 }
 yes(seen.size===target.size,'all branch pairs');
}
const P33=[[4,5,11],[4,12],[4,21,15],[11,14,2,23,13],[11,25,24],[12,13],[12,24],[13,3,6,10,15],[15,1,24]];
const P5=[[1,15],[1,8,17,32,4],[15,21,4],[1,24,25,11,14,2],[1,3],[3,6,10,15],[15,34,2],[2,23,13,12,4],[3,22,27,9,7,2],[3,33,16,20,5,4]];
check(P33,square(25,[3,4,5,6,7]),[[4,13,24],[11,12,15]]);
for(let p of P33)yes((p.length-1)%2===+p.includes(12),'bipartite subdivision');
check(P5,square(34,[2,3,4,5,6,7]),[[1,2,3,4,15]]);
yes(rot(core(square(24)))[0],'24 planar');
for(let r of [3,4,5,6,7])yes(rot(core(square(25,[2,3,4,5,6,7].filter(x=>x!==r))))[0],'25 root '+r);
yes(!K5(square(33)),'33 no K5 subdivision');
for(let r of [2,3,4,5,6,7])yes(!K5(square(34,[2,3,4,5,6,7,8].filter(x=>x!==r))),'34 root '+r);
function chord(n){let A=[];for(let i=1;i<=n;i++)for(let j=i+2;j<=n;j++)A.push([i,j]);return A;}
function line(E){let A=[];for(let i=0;i<E.length;i++)for(let j=i+1;j<E.length;j++)if(E[i].some(x=>E[j].includes(x)))A.push([i+1,j+1]);return A;}
const letter=[[1,3],[1,8],[3,8],[1,4],[1,2],[2,3],[3,4],[2,5,6,8],[4,7,9,8],[2,4]];
check(letter,line(chord(6)),[[1,2,3,4,8]]);
yes(letter.every(x=>x.length%2===0),'all paths odd');
yes(rot(core(line(chord(5))))[0]&&rot(core(chord(6)))[0],'letter thresholds');
check([[1,5],[1,6],[1,7],[2,5],[2,6],[2,7],[3,5],[3,6],[3,7]],chord(7),[[1,2,3],[5,6,7]]);
check([[1,3],[1,4],[1,5],[1,7],[3,6,4],[3,5],[3,7],[4,2,5],[4,7],[5,7]],chord(7),[[1,3,4,5,7]]);
const sig=[[1n,1n,1n],[1n,-1n,-1n],[-1n,1n,-1n],[-1n,-1n,1n]];
const F=z=>(z*z*z-z)/6n;
function walsh(s,t){return [...sig.map(v=>(-3n+v.reduce((r,a,i)=>r+a*s[i],0n))/2n+t),t+6n];}
function card(c,d,t){
 let s=[[c,c,-1n],[d,1n,-1n],[d,1n,1n],[c,c,1n]].map(q=>walsh(q,t));
 let n=s.map(A=>A.reduce((z,x)=>z+F(x),0n));
 yes(s.every(A=>A.every(x=>x>=2n)),'positive');
 for(let A of s){yes(A.reduce((z,x)=>z+x,0n)===5n*t,'sum');yes(A.reduce((z,x)=>z+x*x,0n)===5n*t*t+2n*(c*c+23n),'norm');}
 let a=(d-1n)/2n,b=a+1n;
 yes(n.map(x=>x-n[0]).join(',')===[0n,a*a,b*b,c*c].join(','),'literal squared gaps');
 yes(n[0]===5n*F(t)+t*(c*c+23n)+33n-2n*c*c,'base');
 return n.map(String);
}
// Negative product, then increasing product, gives the increasing order.
console.log('3-4-5 card',card(5n,7n,9n));
let c=5n,d=7n;for(let i=0;i<50;i++){card(c,d,c+4n);[d,c]=[3n*d+4n*c,2n*d+3n*c];}
console.log('Square roots, branch subdivisions, and 50 Pell cards passed.');
