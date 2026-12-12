import fs from 'node:fs';
// Run from repository root. Base generator pinned by the companion note.
let upstream=fs.readFileSync('research/replays/erdos600_three_match_moment_panels.mjs','utf8')
 .replace("import fs from 'node:fs';","").split("for(const second of [false,true]){")[0];
upstream=upstream.replace('const bits=E2.map((_,i)=>1n<<BigInt(i)), out=[];',
 'const bits=E2.map((_,i)=>1n<<BigInt(i)), out=[], pairList=[];')
 .replace('if(!second){out.push(routes.reduce(plus,zero));continue;}',
 'if(!second){out.push(routes.reduce(plus,zero));pairList.push([x,y]);continue;}')
 .replace('return {K:second?E2.length:K,out};','return {K:second?E2.length:K,out,pairList};');
const panel=new Function(upstream+'\nreturn make(false)')();
const A=panel.out,P=panel.pairList;
const algebra=new Function("\nconst Z=[0n,0n], neg=([a,b])=>[b,a], add=([a,b],[c,d])=>[((~(a|b))&c)|(a&(~(c|d)))|(b&d),((~(a|b))&d)|(b&(~(c|d)))|(a&c)];\nconst bv=Array.from({length:460},(_,i)=>1n<<BigInt(i)), loc=new Map(bv.map((x,i)=>[x,i]));\nfunction piv(D){const rows=Array(D), o={rows,rank:0,push(q){while(q[0]||q[1]){const h=q[0]|q[1],b=h&-h,i=loc.get(b);if(q[1]&b)q=neg(q);if(!rows[i]){rows[i]=q;o.rank++;return true;}q=add(q,neg(rows[i]));}return false;}};return o;}\nfunction sub([a,b], map){let val=Z;while(a){const p=a&-a;val=add(val,map[loc.get(p)]);a^=p;}while(b){const p=b&-b;val=add(val,neg(map[loc.get(p)]));b^=p;}return val;}\nfunction kernel(P,withComp=false){const A=P.rows,L=A.length,f=[],s=[];for(let i=0;i<L;i++)(A[i]?s:f).push(i);const map=Array(L).fill(Z);f.forEach((v,j)=>map[v]=[bv[j],0n]);for(let i=L-1;i>=0;i--)if(A[i])map[i]=neg(sub([A[i][0]^bv[i],A[i][1]],map));if(withComp)s.forEach((v,j)=>map[v]=add(map[v],[bv[f.length+j],0n]));return map;}\nreturn {piv,sub,kernel};")();
const {piv,sub,kernel}=algebra;
const id=Array.from({length:81},(_,i)=>i),mod=x=>(x%3+3)%3,V=id.map(i=>[0,1,2,3].map(j=>Math.floor(i/3**j)%3)),idx=x=>x.reduce((s,y,j)=>s+mod(y)*3**j,0),add=(i,j,c=1)=>idx(V[i].map((v,k)=>v+c*V[j][k])),Q=([a,b,c,d])=>mod(a*b+c*c+d*d);
const G=id.map(i=>id.map(j=>i!==j&&!Q(V[add(i,j,-1)])));
const compat=(e,f)=>!e.some((x,a)=>f.some((y,b)=>x===y||(G[x][y]&&G[e[1-a]][y]&&G[x][f[1-b]])));
const C=P.map(q=>P.map(p=>compat(q,p))),ee=P.findIndex(q=>String(q)==='0,4');
const gens=id.slice(1).filter(w=>w<add(0,w,-1)&&Q(V[w])).map(w=>id.map(i=>add(i,w,-mod(Q(V[add(i,w)])-Q(V[i])-Q(V[w]))*Q(V[w]))));
const sim=V.map(([a,b,c,d])=>idx([2*a,b,c+d,c-d]));
function generate(gs){const lst=[id], seen=new Set([id.join(',')]);for(const g of lst)for(const s of gs){const h=g.map(v=>s[v]),k=h.join(',');if(!seen.has(k)){seen.add(k);lst.push(h);}}return lst;}
const group=generate(gens),full=generate([...gens,sim]),stab=group.filter(g=>g[4]===4||g[4]===add(0,4,-1)).map(g=>g[4]===4?g:g.map(v=>add(v,4)));
const to=new Map(P.map(([x,y],i)=>[81*x+y,i])),left=new Set(P.map((p,i)=>C[ee][i]?i:-1).filter(i=>i>=0));
function makeTri(U){for(let a=0;a<U.length;a++){const x=U[a],N=U.slice(a+1).filter(y=>C[x][y]);for(let i=0;i<N.length;i++)for(let j=i+1;j<N.length;j++)if(C[N[i]][N[j]])return true;}return false;}
function reduce(U,S){
 let flag=true;
 while(flag){
  flag=false;if([...S].some(i=>!U.has(i)))return null;
  const SA=[...S];
  for(const i of U){const N=SA.filter(j=>C[i][j]);let tri=false;for(let a=0;a<N.length&&!tri;a++)for(let b=a+1;b<N.length;b++)if(C[N[a]][N[b]]){tri=true;break;}if(tri){U.delete(i);flag=true;}}
  if([...S].some(i=>!U.has(i)))return null;
  for(const i of U){const N=[...U].filter(j=>C[i][j]);if(N.length<3){U.delete(i);flag=true;}else if(N.length===3&&S.has(i))for(const j of N)if(!S.has(j)){S.add(j);flag=true;}}
 }
 return [U,S];
}
function canon(U){
 let best;const deg=id.map(()=>0);for(const [a,b] of U){deg[a]++;deg[b]++;}const max=Math.max(...deg);
 for(const at of id.filter(i=>deg[i]===max)){const L=U.map(([a,b,c])=>[add(a,at,-1),add(b,at,-1),c]);for(const g of full){const out=L.map(([a,b,c])=>{const x=g[a],y=g[b];return x<y?2*to.get(81*x+y)+c-1:2*to.get(81*y+x)+2-c;}).sort((a,b)=>a-b);if(out[0]&1)for(let j=0;j<out.length;j++)out[j]^=1;const s=out.join(',');if(best===undefined||s<best)best=s;}}
 return best;
}
let nOrbits=0,directions=0,noTriple=0,nRemain=0;const classes=new Set(),survivors=[];
while(left.size){const ff=left.values().next().value,p=P[ff],orbit=new Set(stab.map(g=>{const [x,y]=p.map(z=>g[z]).sort((a,b)=>a-b);return to.get(81*x+y);}));for(const j of orbit)if(!left.delete(j))throw Error('orbit');nOrbits++;
 const gap=[],allow=[];for(let i=0;i<P.length;i++)(C[ee][i]&&C[ff][i]?gap:allow).push(i);
 const F=piv(460);for(const i of gap)F.push(A[i]);const d=387-F.rank;if(!d)continue;const K=kernel(F),AA=A.map(r=>sub(r,K)),R=piv(73+d);for(const r of AA)R.push(r);if(R.rank!==d)throw Error('first rank');const W=kernel(R,true),B=AA.map(q=>sub(q,W).map(x=>Number(x>>73n)));
 for(let j=1;j<3**d;j++){const v=Array.from({length:d},(_,i)=>Math.floor(j/3**i)%3);if(v.find(x=>x)!==1)continue;directions++;const U=[];
  B.forEach(([a,b],i)=>{const z=mod(v.reduce((z,x,t)=>z+x*(a>>t&1?1:b>>t&1?2:0),0));if(z)U.push([i,z]);});
  if(makeTri(U.map(([i])=>i)))continue;noTriple++;
  const rr=reduce(new Set(allow),new Set([ee,ff,...U.map(([i])=>i)]));if(!rr)continue;
  if(U.length!==72||rr.some(s=>s.size!==72))throw Error('not locked to first-moment support');
  nRemain++;const directed=U.map(([i,z])=>[...P[i],z]);classes.add(canon(directed));
  survivors.push({p,v});if(survivors.length===1)console.log('representative directed support',JSON.stringify(directed));
 }
}
if(nOrbits!==58||directions!==96||noTriple!==44||nRemain!==18||classes.size!==1)throw Error('census disagreement');
console.log(JSON.stringify({nOrbits,directions,noTriple,nRemain,classes:classes.size,survivors},null,2));
