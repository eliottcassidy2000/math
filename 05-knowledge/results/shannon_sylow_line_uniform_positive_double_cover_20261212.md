# The uniform Sylow incidence obstruction is repaired positively at two

In the [1750-by-1750 Sylow–line incidence](https://github.com/eliottcassidy2000/math/commit/8b7c4a4245857db06ef0b75b314e2a7bc6c83397), uniform demand one has no signed integer lift. **Uniform demand two has a 0/1 lift in both directions.** There is a set of 875 lines with exactly two through every Sylow point, and a set of 875 points with exactly two on every line. Hence a nonnegative integral uniform demand has a nonnegative integral filling iff it is even, in either direction. Necessity is just \(4\sum x_i=1750 k\); sufficiency follows by scaling the binary certificate. Complementing either certificate gives a disjoint second 2-cover.

The same order-25 subgroup yields an additional asymmetry: it fixes **160** binary line covers but **1,152** binary point covers. Both numbers count complements separately. The two orbit incidence matrices are transposes of each other, so their linear ranks and Smith data agree; their binary exact-sum counts need not.

## Quotient coordinates and explicit certificate

Work in the pentagon and pentagram coordinates \(X(i,j),Y(k,l)\) over \(\mathbb F_5\), with cross rule \(l=j+ik\). For \(a,c\in\mathbb F_5\) use the commuting automorphisms
\[
 X(i,j)\mapsto X(i+a,j+c),\qquad
 Y(k,l)\mapsto Y(k,l+ak+c).
\]
The subgroup has 70 orbits of size 25 on each side, verified in the replay. The coefficient between two orbits is the number of incident objects in one orbit for a representative of the other; equal orbit sizes make the two quotient matrices transposes.

Use the exact switch enumeration in the code, and identify the common-line relation as a repair edge with exactly two common repair neighbors, as in [the marked Sylow reconstruction](https://github.com/eliottcassidy2000/math/commit/596423a19aa2173613fc3a1d122cea9a4b8d702d). The lines are its four-cliques, recovered from any edge by adjoining its two common neighbors in the common-line graph. Order the 70 orbits by their least enumeration index; the masks selecting line orbits and point orbits are respectively
\[
\begin{array}{l}
\texttt{1100110010101100010110010110001010101101010001011010010111000001101111},\\
\texttt{1111100000010101100100101011010001001111010010101101100101011110110000}.
\end{array}
\]
Expanding either mask and multiplying by the literal incidence gives exactly 2 at every object on the opposite side. The replay also enumerates all invariant masks: propagate the lower and upper possible row sums, branch on a still-unset binary variable, and check all terminal rows. The two search trees have 7,327 and 3,835 nodes. No conclusion about non-invariant covers or nonuniform demands is taken from those counts.

## Exact replay

```js
const H=Array.from({length:50},()=>[]);function e(a,b){H[a].push(b);H[b].push(a)}
for(let i=0;i<5;i++)for(let x=0;x<5;x++){
e(5*i+x,5*i+(x+1)%5);e(25+5*i+x,25+5*i+(x+2)%5);
for(let j=0;j<5;j++)e(5*i+x,25+5*j+(x+i*j)%5)
}
const E=[];for(let i=0;i<50;i++)for(const j of H[i])if(j>i)E.push([i,j]);E.sort(([a,b],[c,d])=>a-c||b-d);
const bits=E.map((_,i)=>1n<<BigInt(i)),I=new Map(bits.map((x,i)=>[x,i]));
const A=E.map(([a,b])=>E.reduce((m,[u,v],j)=>a!==u&&a!==v&&b!==u&&b!==v&&!H[a].includes(u)&&!H[a].includes(v)&&!H[b].includes(u)&&!H[b].includes(v)?m|bits[j]:m,0n));
const S=[];let calls=0;
function walk(P,Q){calls++;if(Q.length===10){S.push(Q);return;}
 let order=[],color=[],left=P;
 for(let c=1;left;c++){let B=left;while(B){const k=B&-B,j=I.get(k);order.push(j);color.push(c);left^=k;B&=~(k|A[j]);}}
 for(let i=order.length-1;i>=0;i--){if(Q.length+color[i]<10)return;let j=order[i];walk(P&A[j],[...Q,j]);P^=bits[j];}
}
walk((1n<<BigInt(E.length))-1n,[]);
const n=S.length;if(n!==350)throw Error('matching count');

const em=S.map(v=>v.reduce((s,i)=>s|bits[i],0n)),vm=S.map(v=>v.reduce((s,i)=>s|(1n<<BigInt(E[i][0]))|(1n<<BigInt(E[i][1])),0n));
function pc(x){let n=0;while(x){x&=x-1n;n++;}return n;}
const par=Array(n).fill(-1);par[0]=0;let que=[0];for(const a of que)for(let b=0;b<n;b++)if(pc(em[a]&em[b])===1&&pc(vm[a]&vm[b])===2&&par[b]<0){par[b]=1-par[a];que.push(b);}
const F=[], used=S.map(()=>new Set());
for(let i=0;i<350;i++)if(par[i]===0)for(let j=0;j<350;j++)if(par[j]===1&&pc(em[i]&em[j])===1&&pc(vm[i]&vm[j])===2){
 const e=I.get(em[i]&em[j]);F.push([i,j,350+e]);used[i].add(e);used[j].add(e);
}
if(F.length!==1750||used.some((t,i)=>t.size!==10||S[i].some(e=>!t.has(e))))throw Error("switch labels");

const Kadj=Array.from({length:525},()=>[]);for(const f of F)for(const i of f)for(const j of f)if(i!==j)Kadj[i].push(j);
if(Kadj.some(L=>new Set(L).size!==20))throw Error("K batch");
const Q=F.map(f=>{
 const v=new Int16Array(525),w=new Int16Array(525),x=new Int16Array(525);
 for(const i of f){v[i]=1;for(const j of Kadj[i])w[j]++;}
 for(let i=0;i<525;i++)if(w[i])for(const j of Kadj[i])x[j]+=w[i];
 const a=v.map((z,i)=>2+10*z+5*w[i]-x[i]);
 if(a.some(x=>x!==0&&x!==2)||a.reduce((a,b)=>a+b,0)!==180)throw Error("negative patch");
 return F.flatMap((g,i)=>g.every(j=>a[j]===2)?[i]:[]);
});
if(Q.some((z,i)=>z.length!==30||z.includes(i)||z.some(j=>!Q[j].includes(i))))throw Error("neighbor");

const B=Q.map((L,i)=>L.filter(j=>L.reduce((s,u)=>s+ +Q[j].includes(u),0)===2));
const lkey=L=>L.sort((a,b)=>a-b).join(":"), lIds=new Map();
for(let i=0;i<1750;i++)for(const j of B[i])if(i<j){
 const L=[i,j,...B[i].filter(k=>B[j].includes(k))];if(L.length!==4)throw Error("line");
 const s=lkey(L);if(!lIds.has(s))lIds.set(s,lIds.size);
}
const lines=[...lIds.keys()].map(s=>s.split(":").map(Number)), inc=Array.from({length:1750},()=>[]);
lines.forEach((L,i)=>L.forEach(v=>inc[v].push(i))); if(lines.length!==1750||inc.some(z=>z.length!==4))throw Error("incidence");
const eIds=new Map(E.map(([a,b],i)=>[50*a+b,i])),sIds=new Map(em.map((t,i)=>[t,i]));
const fKey=(i,j,e)=>[Math.min(i,j),Math.max(i,j),e].join(":"),fIds=new Map(F.map(([i,j,e],k)=>[fKey(i,j,e),k]));
const mod=x=>(x%5+5)%5;
const map=(a,c)=>Array.from({length:50},(_,u)=>{
 const i=Math.floor(u%25/5),j=u%5;return u<25?5*mod(i+a)+mod(j+c):25+5*i+mod(j+a*i+c);
});
function lifts(g){
 for(let i=0;i<50;i++)for(let j=0;j<50;j++)if(H[i].includes(j)!==H[g[i]].includes(g[j]))throw Error("automorphism");
 const ge=E.map(([a,b])=>eIds.get(50*Math.min(g[a],g[b])+Math.max(g[a],g[b])));
 const M=S.map(z=>sIds.get(z.reduce((s,e)=>s|bits[ge[e]],0n)));
 const P=F.map(([i,j,e])=>fIds.get(fKey(M[i],M[j],350+ge[e-350])));
 return [P,lines.map(L=>lIds.get(lkey(L.map(i=>P[i]))))];
}
function orb(p){
 const a=new Int16Array(1750).fill(-1),b=[];
 for(let i=0;i<1750;i++)if(a[i]<0){
  const U=new Set([i]);for(const j of U)for(const g of p)U.add(g[j]);
  for(const j of U)a[j]=b.length;b.push([...U]);
 }
 return [a,b];
}
const a=lifts(map(1,0)),c=lifts(map(0,1));

for(const dual of [false,true]){
 const G=[a,c].map(x=>dual?[x[1],x[0]]:x),tab=dual?lines:inc;
 const [,X]=orb(G.map(g=>g[0])),[y,Y]=orb(G.map(g=>g[1]));
 const A=X.map(([i])=>{let M=new Map;for(const j of tab[i])M.set(y[j],1+(M.get(y[j])||0));return [...M];});
 const adj=Y.map(()=>[]);A.forEach((row,i)=>row.forEach(([j])=>adj[j].push(i)));
 let calls=0,hit=null,total=0;
 function sub(z){
  calls++;
  let ch=true;while(ch){
   ch=false;
   for(const row of A){
    let low=0,high=0;for(const [j,c] of row){if(z[j]===1)low+=c;if(z[j]!==0)high+=c;}
    if(low>2||high<2)return;
    for(const [j,c]of row)if(z[j]<0){
     const v=low+c>2?0:high-c<2?1:-1;if(v>=0){z[j]=v;ch=true;}
    }
   }
  }
  let j=-1;for(let i=0;i<Y.length;i++)if(z[i]<0&&(j<0||adj[i].length>adj[j].length))j=i;
  if(j<0){if(!hit)hit=z;total++;return;}
  for(const v of [1,0]){const a=z.slice();a[j]=v;sub(a);}
 }
 sub(new Int8Array(Y.length).fill(-1));
 if(X.length!==70||Y.length!==70||X.some(L=>L.length!==25)||Y.some(L=>L.length!==25)||total!==(dual?1152:160))throw Error('orbit census');
 console.log(dual,X.length,Y.length,calls,total,hit?[...hit].join(""):null);
 if(hit){
  const x=[...y].map(v=>hit[v]);
  if(x.reduce((a,b)=>a+b,0)!==875||tab.some(f=>f.reduce((z,i)=>z+x[i],0)!==2))throw Error("invalid");
 }
}
```
