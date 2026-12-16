const n=4,par=(x)=>{let r=0;while(x){r^=1;x&=x-1;}return r;};
const flags=[];for(let u=1;u<2**n;u++)for(let a=1;a<2**n;a++)if(par(u&a))flags.push([u,a]);
const bits=flags.map((_,i)=>1n<<BigInt(i)), keys=new Map(bits.map((x,i)=>[x,i]));
const A=flags.map(([u,a],i)=>flags.reduce((s,[v,b],j)=>i!==j&&(!par(u&b)||!par(v&a))?s|bits[j]:s,0n));
function pivot(M,q){
 const B=M.map(r=>r.slice()), cols=[], rows=M.map((_,i)=>i);
 for(let j=0,k=0;j<M.length&&k<4;j++){
 let z=B.findIndex((r,i)=>i>=k&&(r[j]&1));if(z<0)continue;
 [rows[k],rows[z]]=[rows[z],rows[k]];[B[k],B[z]]=[B[z],B[k]];
 for(let i=k+1;i<M.length;i++)if(B[i][j]&1)B[i]=B[i].map((a,l)=>a^B[k][l]);
 cols.push(j);k++;
 }
 if(cols.length!==4)throw Error("bad rank");return [rows.slice(0,4),cols];
}
const mod=(x,p)=>(x%p+p)%p;
function inv(P){
 const T=P.map((r,i)=>[...r,...P.map((_,j)=>+(i===j))]);
 for(let j=0;j<4;j++){
 const k=T.findIndex((r,i)=>i>=j&&(r[j]&1));if(k<0)throw Error("bad pivot");
 [T[k],T[j]]=[T[j],T[k]];const d=T[j][j];T[j]=T[j].map(v=>mod(v*d,4));
 for(let i=0;i<4;i++)if(i!==j){const a=T[i][j];T[i]=T[i].map((v,l)=>mod(v-a*T[j][l],4));}
 }
 return T.map(r=>r.slice(4));
}
function check(S,forced=[]){
 const M=S.map(i=>S.map(j=>par(flags[i][0]&flags[j][1]))),n=S.length,[a,b]=pivot(M),na=M.map((_,i)=>i).filter(i=>!a.includes(i)),nb=M.map((_,i)=>i).filter(i=>!b.includes(i)),P=inv(a.map(i=>b.map(j=>M[i][j])));
 const L=na.map(i=>M.map((_,j)=>a.includes(j)?mod(-b.reduce((s,k,z)=>s+M[i][k]*P[z][a.indexOf(j)],0),4):+(i===j)));
 const R=M.map((_,i)=>nb.map(j=>b.includes(i)?mod(-a.reduce((s,k,z)=>s+P[b.indexOf(i)][z]*M[k][j],0),4):+(i===j)));
 const W=na.flatMap((i,r)=>nb.map((j,c)=>mod(M[i][j]+a.reduce((s,k,z)=>s+L[r][k]*M[k][j],0),4)));
 if(W.some(x=>x&1))throw Error("not even");
 let target=W.reduce((s,v,i)=>s|(BigInt(v/2)<<BigInt(i)),0n);forced.forEach(([i,j,b],k)=>{if(b)target|=1n<<BigInt(W.length+k);});
 const B=new Map();
 for(let i=0;i<n;i++)for(let j=0;j<n;j++)if(M[i][j]||!M[j][i]){
 let w=0n;for(let l=0;l<na.length;l++)for(let k=0;k<nb.length;k++)if(L[l][i]&R[j][k]&1)w|=1n<<BigInt(l*nb.length+k);
 forced.forEach(([a,b],k)=>{if(a===i&&b===j)w|=1n<<BigInt(W.length+k);});let z=1n<<BigInt(i*n+j);
 while(w){const h=w&-w;if(!B.has(h)){B.set(h,[w,z]);break;}const [f,g]=B.get(h);w^=f;z^=g;}
 }
 let ops=0n;
 while(target){const h=target&-target;if(!B.has(h))return null;const [f,g]=B.get(h);target^=f;ops^=g;}
 const C=M.map((r,i)=>r.map((v,j)=>v+2*Number((ops>>BigInt(i*n+j))&1n)));
 if(C.some((r,i)=>r.some((x,j)=>i!==j&&(x*C[j][i])%4)))throw Error("pairs");
 if(na.some((i,r)=>nb.some(j=>mod(C[i][j]-b.reduce((s,k,z)=>s+C[i][k]*inv(a.map(i=>b.map(j=>C[i][j])))[z].reduce((q,v,h)=>q+v*C[a[h]][j],0),0),4)))) throw Error("not rank");
 return C;
}

let banks=[];
function search(P,S){
 if(S.length>=11) { if(S.length===12)throw Error("size twelve"); banks.push(S); }
 let z=P,c=S.length;while(z&&c<11){c++;z&=z-1n;}if(c<11)return;
 while(P){const b=P&-P,i=keys.get(b);P^=b;search(P&A[i],[...S,i]);}
}
// GL(4,2) acts transitively on the 120 pointed flags. Anchor ([1],[1]).
search(A[0],[0]);if(banks.length!==616)throw Error("anchored census");
const fids=new Map(flags.map((f,i)=>[f.join(","),i])), transforms=[];
for(let a=0;a<4;a++)for(let b=0;b<4;b++)if(a!==b)
 transforms.push(flags.map(([u,v])=>fids.get([u^(((u>>a)&1)<<b),v^(((v>>b)&1)<<a)].join(","))));
const rest=new Map(banks.map(s=>[s.join(","),s])), orbits=[], orbitSets=[];
while(rest.size){
 const rep=rest.values().next().value, seen=new Set([rep.join(",")]), stack=[rep];let anchored=0;
 while(stack.length){const now=stack.pop();if(now[0]===0){rest.delete(now.join(","));anchored++;}
  for(const T of transforms){const next=now.map(a=>T[a]).sort((a,b)=>a-b),str=next.join(",");
   if(!seen.has(str)){seen.add(str);stack.push(next);}
  }
 }
 if(seen.size!==3360||anchored!==308)throw Error("orbit size");
 orbitSets.push(seen);orbits.push(rep);
}
if(orbits.length!==2)throw Error("number of orbits");
const trans=orbits[1].map(i=>fids.get([...flags[i]].reverse().join(","))).sort((a,b)=>a-b).join(",");
if(!orbitSets[0].has(trans))throw Error("transpose");
const result=[];
for(const [i,S] of orbits.entries()){
 const C=S.map(i=>S.map(j=>par(flags[i][0]&flags[j][1]))), sites=[];
 for(let a=0;a<11;a++)for(let b=a+1;b<11;b++)if(!C[a][b]&&!C[b][a])sites.push([a,b],[b,a]);
 if(sites.length!==8)throw Error("four two-way zeros");
 const allowed=[];
 for(let m=0;m<256;m++){
  const f=sites.map(([a,b],j)=>[a,b,(m>>j)&1]);
  if(check(S,f))allowed.push(f.map(x=>x[2]).join(""));
 }
 if(JSON.stringify(allowed)!==JSON.stringify([i===0?"11000000":"00110000"]))throw Error("dyadic bits");
 result.push({representative:S.map(i=>flags[i]),sites,allowed});
}
console.log(JSON.stringify(result));