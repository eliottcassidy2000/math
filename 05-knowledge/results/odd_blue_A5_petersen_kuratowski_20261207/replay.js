/* node replay.js */
function make(){
function bits(n){const e=[];for(let i=0;i<n;i++)for(let j=i+2;j<n;j++)e.push([i,j]);return e;}
function canon(r) {
 const n=r.length, deg=r.map(v=>{let d=0;for(;v;v&=v-1)d++;return d;});let best=Infinity;
 const ord=[];
 function go(ms,c){if(ord.length===n){best=Math.min(best,c);return;}let dmin=Infinity;
 for(let i=0;i<n;i++)if(!(ms>>i&1))dmin=Math.min(dmin,deg[i]);
 for(let i=0;i<n;i++)if(!(ms>>i&1)&&deg[i]===dmin){let z=c;for(const v of ord)z=2*z+(r[v]>>i&1);ord.push(i);go(ms|1<<i,z);ord.pop();}}
 go(0,0);return best;
}
function c3(r){const n=r.length;let v=n*(n-1)*(n-2)/6;for(let x of r){let d=0;for(;x;x&=x-1)d++;v-=d*(d-1)/2;}return v;}

function portcanon(r){const n=r.length,deg=r.map(v=>{let d=0;for(;v;v&=v-1)d++;return d;});let best=Infinity;const ord=[0];function go(mask,c){
 if(ord.length===n-1){let z=c;for(const i of ord)z=2*z+(r[i]>>(n-1)&1);if(z<best)best=z;return;}
 let q=Infinity;for(let i=1;i<n-1;i++)if(!(mask>>i&1))q=Math.min(q,deg[i]);for(let i=1;i<n-1;i++)if(!(mask>>i&1)&&deg[i]===q){let z=c;for(const j of ord)z=2*z+(r[j]>>i&1);ord.push(i);go(mask|1<<i,z);ord.pop();}}
 go(1,0);return best;}
function graph(n){
 const E=bits(n),idx=new Map(E.map(([i,j],k)=>[i+","+j,k])),orbs=[];
 for(let k=0;k<E.length;k++){const [i,j]=E[k],l=idx.get((n-1-j)+","+(n-1-i));if(k<=l)orbs.push([k,l]);}
 const R=x=>{const r=Array(n).fill(0);for(let j=1;j<n;j++)r[j-1]|=1<<j;E.forEach(([i,j],k)=>{if(x>>k&1)r[i]|=1<<j;else r[j]|=1<<i;});return r;};
 const lines=[];
 for(let code=0;code<2**(orbs.length-1);code++){let k=0;orbs.forEach(([i,j],a)=>{if(code>>a&1)k|=(1<<i)|(1<<j);});let r=R(k),s=R(k^((1<<E.length)-1));if(c3(r)&1)[r,s]=[s,r];lines.push([r,s]);}
 return lines;}
function minimum(r){let min=Infinity,max=0;for(let a of r){let d=0;for(;a;a&=a-1)d++;min=Math.min(min,d);max=Math.max(max,d);}return [min,r.length-1-max];}
function find(lines,marked,prune=0){
 const G=new Map, ex=new Map;
 for(const rs of lines){const ord=rs.map((r)=>canon(r)), a=ord[0]+"/"+(marked===0?portcanon(rs[0]):""),b=ord[1]+"/"+(marked===1?portcanon(rs[1]):"");
 if(prune&&marked>=0&&minimum(rs[marked]).some(x=>x<2))continue;
 if(!G.has(a))G.set(a,new Set);G.get(a).add(b);ex.set(a+","+b,rs);}
 const S=[...G.keys()];let k33=0,c4=0,wit=null;for(let i=0;i<S.length;i++)for(let j=i+1;j<S.length;j++){const a=S[i],b=S[j];if(a.split("/")[0]===b.split("/")[0])continue;const T=[...G.get(a)].filter(x=>G.get(b).has(x));c4+=T.length*(T.length-1)/2;if(T.length>=3)for(let k=j+1;k<S.length;k++){const c=S[k];if(c.split("/")[0]===a.split("/")[0]||c.split("/")[0]===b.split("/")[0])continue; const U=T.filter(x=>G.get(c).has(x));for(let p=0;p<U.length;p++)for(let q=p+1;q<U.length;q++)for(let z=q+1;z<U.length;z++){const V=[U[p],U[q],U[z]];if(new Set(V.map(s=>s.split("/")[0])).size!==3)continue;k33++;if(!wit)wit={A:[a,b,c],B:V,rows:[a,b,c].map(s=>V.map(t=>ex.get(s+","+t)))};}}}
 return {k33,c4,wit};
}return {graph,find};
}
function bits(n){const e=[];for(let i=0;i<n;i++)for(let j=i+2;j<n;j++)e.push([i,j]);return e;}
function canon(r) {
 const n=r.length, deg=r.map(v=>{let d=0;for(;v;v&=v-1)d++;return d;});let best=Infinity;
 const ord=[];
 function go(ms,c){if(ord.length===n){best=Math.min(best,c);return;}let dmin=Infinity;
 for(let i=0;i<n;i++)if(!(ms>>i&1))dmin=Math.min(dmin,deg[i]);
 for(let i=0;i<n;i++)if(!(ms>>i&1)&&deg[i]===dmin){let z=c;for(const v of ord)z=2*z+(r[v]>>i&1);ord.push(i);go(ms|1<<i,z);ord.pop();}}
 go(0,0);return best;
}
function c3(r){const n=r.length;let v=n*(n-1)*(n-2)/6;for(let x of r){let d=0;for(;x;x&=x-1)d++;v-=d*(d-1)/2;}return v;}


const {graph,find}=make();
function verify(t,m){if(!t)throw Error(m);}
const h5=find(graph(5),-1), h7=find(graph(7),-1);
verify(h5.k33===0&&h5.c4===1,"order five");
verify(h7.k33===4&&h7.c4===372,"order seven");
verify(find(graph(7),0).k33===0&&find(graph(7),1).k33===0,"ordered-port refinement");
for (const n of [5,7]){
 const neigh=new Map(); for(const [r,s] of graph(n)){
  for(const [a,b] of [[canon(r),canon(s)],[canon(s),canon(r)]]){
   if(!neigh.has(a))neigh.set(a,new Set());neigh.get(a).add(b);
  }
 }
 const degrees=[...neigh.values()].map(Q=>Q.size),edges=degrees.reduce((x,y)=>x+y,0)/2;
 verify(Math.max(...degrees)===(n===5?3:9),"maximum");
 verify(edges===(n===5?8:246),"simple support");
 if(n===5)verify(degrees.filter(d=>d===1).length===4&&degrees.filter(d=>d===3).length===4,"five shape");
}
console.log(JSON.stringify(h7));
