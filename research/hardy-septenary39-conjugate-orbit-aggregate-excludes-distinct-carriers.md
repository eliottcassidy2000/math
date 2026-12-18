# No distinct bank at any scale on the named 410- or 392-row carriers

This drops all symmetry restrictions on the *bank*, while keeping the [two specified full-Fano-stable carriers](https://github.com/eliottcassidy2000/abstract-structures/blob/1a3e99caefdd1f21a110dfd377d6670e7862fb81/abstract-concepts/septenary39-order21-exact-conductors-on-392-and-410-carriers.md). It does not exclude width 39 on other carriers.

* **Distinct rows:** neither carrier admits a positive bank at any scale, even an asymmetric one.
* **Repeats allowed:** on the 392-row carrier all scales 1–14 fail even without symmetry; scale 16 is known to work. Scale 15 is left undecided. On the 410-row carrier scales 1, 2, 3, 4, 6, 8, 11 fail.

## Orbit totals are integers even when orbit averages are not

For the Singer normalizer H of order 21, let h_O be the total count of selected rows in permutation orbit O. Summing the equations of an arbitrary bank over H produces a constant coefficient on every row in O equal to `21 h_O/|O|`. Thus the normalized column is the usual orbit-summed incidence column times `21/|O|`; the RHS is `21 d D`. Here h_O is an integer even if the *average* multiplicity isn't. For distinct rows add the cap `h_O ≤ |O|`. This necessary condition does not assume H acts on the selected rows. Since the full carrier is Fano-stable, precisely the same constraints apply for each conjugate of H.

The exact capped search leaves no scale on 392 rows and only scale five on 410 rows (39d cannot exceed carrier size). At scale five the 410-row normalizer orbit totals are unique. Conjugating them supplies 208 distinct aggregate equations. Appending those to the 1,225 named transport equations creates a binary linear system with coefficient rank 390 and an inconsistent row. The all-scale distinct obstruction follows. This last step is not a parity claim about the original transport alone: it uses the exact orbit totals forced by integrality, positivity and the no-repeat caps.

## Replay (Node.js)

Run the [minimum-lift setup](https://github.com/eliottcassidy2000/math/blob/ca343eb82eeaab48f143e43f200b8b5e88fbf623/research/littlewood-septenary39-outside-all-minimum-invariant-lifts.md) through the assertion ending with `throw Error("lift carrier");`. Append the code below. The modular enumeration is an exact integer test: the coefficient bounds in the tested range fit below 1009; pivot residues determine actual pivot integers, and leaf checks use original integer equations.

```js
const g=V.map(x=>gi.indexOf(x)+1);
 return 35*ID.get(idx(T[Math.floor(i/35)].map(x=>g[x-1])))+ID.get(idx(T[i%35].map(x=>gt[x-1])));
};
for(let i=0;i<1225;i++)if(!seenCells.has(i)){
 reps.push(i);for(const z of GA)seenCells.add(cact(i,z));
}
const keys=[...C.keys()];
const out=liftCounts(keys.map(k=>reps.map(i=>C.get(k)[i])),reps.map(i=>8*desired[i]));
const simple=out.solutions.filter(S=>S.every(([,n])=>n===1));
if(reps.length!==15||out.solutions.length!==12||simple.length!==3||out.nodes!==54||out.tries!==378)throw Error("invariant lift census");
const is=new Set(out.solutions.flatMap(S=>S.map(([i])=>i)));
const all=[...is].flatMap(i=>[...new Map(GA.map(g=>{const P=act([...keys[i]].map(Number),g);return [P.join(),P]})).values()]);
if(is.size!==16||all.length!==1204)throw Error("lift carrier");

const g=V.map(x=>(x&1?2:0)^(x&2?4:0)^(x&4?3:0));
const sets=[["410",["1342756","2143576","1234657","1235476","1254637","1275463","1367452"]],["392",["2143576","1234657","1275463","1543276","1237654","1247356","1256437","1367452"]]];
const compose=(u,w)=>w.map(j=>u[j-1]);
const powers=[g];while(powers.length<7)powers.push(compose(g,powers.at(-1)));
const norm=GA.filter(([hInv])=>{const h=V.map(i=>hInv.indexOf(i)+1);const c=compose(h,compose(g,hInv)).join();return powers.some(u=>u.join()===c);});
const rowRep=[],SEEN=new Set();
for(let i=0;i<1225;i++)if(!SEEN.has(i)){rowRep.push(i);for(const a of norm)SEEN.add(cact(i,a));}
const RE=new Map(rowRep.map((j,i)=>[j,i]));const seen=new Set(),B=[];
for(const P of perms)if(!seen.has(P.join())){
 const orbit=[...new Map(norm.map(a=>{const q=act(P,a);return[q.join(),q];})).values()];
 orbit.forEach(q=>seen.add(q.join()));
 const col=Array(rowRep.length).fill(0);for(const q of orbit)for(const j of cells(q))if(RE.has(j))col[RE.get(j)]++;
 B.push({key:P.join(""),P,orbit,col});
}
const TT=rowRep.map(j=>desired[j]),XX=B.map(x=>[x.orbit.length,x.col.map(y=>21*y/x.orbit.length)]);

function bound(U,d,distinct=true){
const p=1009,n=U.length,A=TT.map((y,i)=>U.map(j=>XX[j][1][i]).concat(d*y%1009));
const cap=U.map(j=>TT.reduce((m,y,i)=>XX[j][1][i]?Math.min(m,Math.floor(d*y/XX[j][1][i])):m,distinct?XX[j][0]:1008));
const mod=x=>(x%p+p)%p, iv=x=>{let y=1;while(x*y%p!==1)y++;return y;};
const piv=[],free=[];let r=0;
for(const j of cap.map((_,i)=>i).sort((i,j)=>cap[j]-cap[i])){
const e=A.findIndex((b,k)=>k>=r&&b[j]);if(e<0){free.push(j);continue;}
[A[r],A[e]]=[A[e],A[r]];const y=iv(A[r][j]);A[r]=A[r].map(x=>x*y%p);
for(let i=0;i<A.length;i++)if(i!==r&&A[i][j]){const t=A[i][j];A[i]=A[i].map((x,k)=>mod(x-t*A[r][k]));}
piv.push(j);r++;
}
if(A.slice(r).some(b=>b[n]))return {nodes:0,sol:null};
free.sort((a,b)=>cap[b]-cap[a]);const F=free.length;
const M=(1n<<BigInt(p))-1n, bit=Array.from({length:p},(_,x)=>1n<<BigInt(x));
const ok=Array.from({length:F+1},()=>Array(r).fill(0n));
for(let i=0;i<r;i++)ok[F][i]=(1n<<BigInt(cap[piv[i]]+1))-1n;
for(let k=F-1;k>=0;k--)for(let i=0;i<r;i++){
 const y=ok[k+1][i],a=A[i][free[k]];let s=0n;
 for(let h=0;h<=cap[free[k]];h++){const j=BigInt(a*h%p);s|=((y<<j)|(y>>BigInt(p-Number(j))))&M;}
 ok[k][i]=s;
}
const x=Array(n).fill(0), v=A.slice(0,r).map(b=>b[n]);let nodes=0;const sols=[];
function f(k){
 nodes++;
 for(let i=0;i<r;i++)if(!(ok[k][i]&bit[mod(v[i])]))return null;
 if(k===F){for(let i=0;i<r;i++)x[piv[i]]=mod(v[i]);if(TT.every((a,i)=>d*a===U.reduce((s,u,k)=>s+x[k]*XX[u][1][i],0)))sols.push(x.map((h,k)=>[B[U[k]].key,h]));return null;}
 const j=free[k],sv=v.slice();
 for(let h=0;h<=cap[j];h++){x[j]=h;const w=f(k+1);if(w)return w;for(let i=0;i<r;i++)v[i]-=A[i][j];}
 for(let i=0;i<r;i++)v[i]=sv[i];return null;
}
const sol=f(0);return {nodes,sols,r,F};
}


for (const [i,[name,K]] of sets.entries()){
 const pool=new Set(K.flatMap(k=>GA.map(g=>act([...k].map(Number),g).join(""))));
 const U=B.map((_,j)=>j).filter(j=>pool.has(B[j].key));
 if(pool.size!==Number(name))throw Error("pool");
 const bad=[];
 for(let d=1;d<=15;d++){
  if(!bound(U,21*d,false).sols.length)bad.push(d);
 }
 if(bad.join(",")!==(i===0?"1,2,3,4,6,8,11":"1,2,3,4,5,6,7,8,9,10,11,12,13,14"))throw Error("multiset");
 const poss=[];
 for(let d=1;d<=Math.floor(pool.size/39);d++)if(bound(U,21*d).sols.length)poss.push(d);
 if(poss.join(",")!==(i===0?"5":""))throw Error("distinct");
}

const K=sets[0][1], P=[...new Map(K.flatMap(k=>GA.map(g=>{const u=act([...k].map(Number),g);return [u.join(""),u]}))).values()];
const pi=new Map(P.map((p,i)=>[p.join(""),i])),U=B.map((_,i)=>i).filter(i=>pi.has(B[i].key));
const w=bound(U,105).sols;if(w.length!==1)throw Error("aggregate uniqueness");
const M=new Map(w[0]), col=Array.from({length:1225},()=>0n);
for(let i=0;i<P.length;i++)for(const j of cells(P[i]))col[j]|=1n<<BigInt(i);
const extra=new Map;
for(const j of U)for(const g of GA){
 let z=0n;
 for(const y of B[j].orbit)z|=1n<<BigInt(pi.get(act(y,g).join("")));
 if(extra.has(z)&&extra.get(z)!==M.get(B[j].key))throw Error("inconsistent conj totals");
 extra.set(z,M.get(B[j].key));
}
const rows=col.map((v,i)=>v|BigInt(desired[i]%2)<<410n).concat([...extra].map(([v,n])=>v|BigInt(n%2)<<410n));
let rank=0;
for(let j=0;j<410;j++){
 const b=1n<<BigInt(j), k=rows.findIndex((v,i)=>i>=rank&&v&b);if(k<0)continue;
 [rows[k],rows[rank]]=[rows[rank],rows[k]];for(let i=rank+1;i<rows.length;i++)if(rows[i]&b)rows[i]^=rows[rank];
 rank++;
}
if(extra.size!==208||rank!==390||!rows.slice(rank).some(v=>v===1n<<410n))throw Error("conjugate parity");
console.log("all checks pass");

```
