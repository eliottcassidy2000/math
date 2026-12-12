# Nested optimal odd-distance quartet banks through 20 nonroot labels

[Hadamard](https://github.com/eliottcassidy2000/math/commit/d7c27ac2acdd8eede0dfd4191adbc2e346f534c7) proves that for each fixed odd distance the degree bound eventually holds at all orders. The finite replay below closes the complementing small-order tests: for every m from 4 through 20, every odd d from 3 through 2m-5 attains the exact distinct-report budget ceil(d binom(m,2)/2). Moreover, at each m there is *one nested sequence* of banks that achieves all these odd distances by adding a 2-factor at each step. There are 153 verified (m,d) instances. Combining with the [even-distance theorem](https://github.com/eliottcassidy2000/math/commit/a9c7276dfc87344a4029887e1eb290fb372ab28b), all feasible noisy distances d>=2 are exact through order 20.

## Construction and certification

The comparison graph is L(K_m); its N=binom(m,2) vertices are the comparisons. Reserve a Hamilton cycle using Euler transitions on K_m, or on K_m minus a matching with the missing edges inserted at a chosen endpoint for even m. In the reserved cycle take alternate edges; for odd N also take the closing edge incident to the unmatched vertex. This is an edge cover J of ceil(N/2) edges. It has degree one at every vertex except for one vertex of degree two if N is odd.

Factor the remaining even-regular graph by orienting Euler circuits and successively matching its directed bipartite representation. Order the resulting 2-factors F_i. The odd-d candidate is J union F_1 union ... union F_((d-1)/2). It has optimal edge count and the correct vertex degrees by construction, but that fact alone does not show d-edge-connectivity. The replay checks *every cut* through an exact global cut computation. It uses a fixed seed to generate the orders; the first factorization tested works at every listed m except m=15, where the second one works for the entire nested sequence. Nothing statistical is assumed of a candidate accepted by the certificate.

The lower bound is under the order promise: adjacent transposition changes one comparison, forcing each comparison vertex to have degree at least d. The verified upper bounds work without that promise. This is a finite certificate, not a uniform theorem that these complementing factorizations work at every m.

```js
function euler(n,E){
 const res=[],inc=Array.from({length:n},()=>[]),used=new Set(),p=Array(n).fill(0);
 E.forEach(([u,v],i)=>{inc[u].push([v,i]);inc[v].push([u,i]);});
 for(let s=0;s<n;s++){
   while(p[s]<inc[s].length&&used.has(inc[s][p[s]][1]))p[s]++;
   if(p[s]===inc[s].length)continue;
   const st=[s],trail=[];
   while(st.length){
     const v=st.at(-1);
     while(p[v]<inc[v].length&&used.has(inc[v][p[v]][1]))p[v]++;
     if(p[v]===inc[v].length)trail.push(st.pop());
     else{const [w,i]=inc[v][p[v]++];used.add(i);st.push(w);}
   }
   if(trail[0]!==trail.at(-1))throw Error("not Eulerian");
   res.push(trail);
 }
 return res;
}
function mincut(n,E){
 const a=Array.from({length:n},()=>Array(n).fill(0));
 for(const [i,j] of E)a[i][j]++,a[j][i]++;
 const live=Array.from({length:n},(_,i)=>i);let ans=Infinity;
 while(live.length>1){
   const w=Array(n).fill(0), used=new Set();let prev=-1;
   for(let k=0;k<live.length;k++){
     const v=live.filter(i=>!used.has(i)).reduce((x,i)=>x<0||w[i]>w[x]?i:x,-1);
     if(k===live.length-1){ans=Math.min(ans,w[v]);for(const j of live)if(j!==v&&j!==prev)a[prev][j]+=a[v][j],a[j][prev]=a[prev][j]; live.splice(live.indexOf(v),1);break;}
     prev=v;used.add(v);for(const j of live)w[j]+=a[v][j];
   }
 }
 return ans;
}

let state=123456789;
const rnd=n=>(state=xorshift(state))%n;
function xorshift(s){s^=s<<13;s^=s>>>17;s^=s<<5;return s>>>0;}
function shuf(a){for(let i=a.length-1;i>0;i--){const j=rnd(i+1);[a[i],a[j]]=[a[j],a[i]];}return a;}
function bank(m){
 const E=[],n=m*(m-1)/2, idx=new Map(), key=(i,j)=>Math.min(i,j)*m+Math.max(i,j);
 for(let i=0;i<m;i++)for(let j=i+1;j<m;j++)idx.set(key(i,j),E.push([i,j])-1);
 const L=[];
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(E[i].some(u=>E[j].includes(u)))L.push([i,j]);
 const removed=(i,j)=>m%2===0&&Math.min(i,j)%2===0&&Math.abs(i-j)===1;
 const [T]=euler(m,shuf(E.filter(([i,j])=>!removed(i,j)))), H=[], done=new Set();
 for(let i=0;i<T.length-1;i++){const v=T[i];if(m%2===0&&v%2===0&&!done.has(v)){done.add(v);H.push(idx.get(key(v,v+1)));}H.push(idx.get(key(v,T[i+1])));}
 if(new Set(H).size!==n||H.length!==n)throw Error("Hamilton cycle");
 const hkey=(i,j)=>Math.min(i,j)*n+Math.max(i,j);
 const Hkeys=new Set(H.map((u,i)=>hkey(u,H[(i+1)%n])));
 if(L.filter(([u,v])=>Hkeys.has(hkey(u,v))).length!==n)throw Error("bad Hamilton transitions");
 const dir=Array.from({length:n},()=>new Set());
 for(const T of euler(n,shuf(L.filter(([u,v])=>!Hkeys.has(hkey(u,v))))))for(let k=0;k<T.length-1;k++)dir[T[k]].add(T[k+1]);
 const fac=[];
 while(dir.some(s=>s.size)){
   const M=Array(n).fill(-1);
   function aug(v,seen){for(const u of dir[v])if(!seen.has(u)){seen.add(u);if(M[u]<0||aug(M[u],seen)){M[u]=v;return true;}}return false;}
   for(const v of shuf(Array.from({length:n},(_,v)=>v)))if(!aug(v,new Set()))throw Error("missing factor");
   fac.push(M.map((v,u)=>[v,u]));M.forEach((v,u)=>dir[v].delete(u));
 }
 const q=rnd(n), J=[];
 for(let j=0;j<n;j+=2)J.push([H[(q+j)%n],H[(q+j+1)%n]]);
 const legal=new Set(L.map(([x,y])=>hkey(x,y)));
 const used=[...J,...fac.flat()].map(([x,y])=>hkey(x,y));
 if(new Set(used).size!==used.length||used.some(k=>!legal.has(k)))throw Error("not a simple legal bank");
 return [n,shuf(fac),J];
}
const results=[];
for(let m=4;m<=20;m++){
 const D=2*(m-2);let accepted=0;
 for(let trial=1;trial<=30&&!accepted;trial++){
   const [n,F,J]=bank(m);let ok=true;
   for(let d=3;d<D;d+=2){
     const B=[...J,...F.slice(0,(d-1)/2).flat()];
     if(B.length!==Math.ceil(d*n/2))throw Error([m,d,"cost"]);
     if(mincut(n,B)!==d){ok=false;break;}
   }
   if(ok)accepted=trial;
 }
 if(!accepted)throw Error([m,"no nested bank"]);
 results.push([m,accepted,m-3]);
}
console.log(results);
```
