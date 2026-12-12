# Noisy rooted quartets: all even distances and an upper band of odd distances

This extends [Neményi's eleven-label theorem](https://github.com/eliottcassidy2000/math/commit/a60ca414ac3ef37a63790b64b116e8c15b561152). For m nonroot labels, let N=binom(m,2), D=2(m-2), and index the comparison variables by the edges of K_m. A rooted signed quartet reads the XOR of two incident comparison variables. A bank is a simple graph of selected edges in L(K_m); reports are not repeated.

The optimum at distance d is exactly ceil(dN/2) for:
- every even 2<=d<=D, for odd AND even m>=3;
- every d=D-t with 0<=t<=floor(m/2)-1;
- additionally t=(m-1)/2 for odd m>=11.

The upper bounds guarantee d-edge-connectivity, hence work without the order promise. For the lower bound, any given comparison can change alone by placing its endpoints adjacent in a total order and transposing them. Every comparison variable must therefore have degree at least d even in the order fiber.

## All even distances

[Bryant, Herke, Maenhaut and Smith](https://arxiv.org/abs/2012.00988) give a Hamilton decomposition of L(G) if G is even-regular Hamiltonian, or if G is odd-regular and contains a Hamiltonian 3-factor. The first case covers K_m for odd m. For even m>=4, take a Hamilton cycle of K_m and add the matching pairing antipodal vertices on that cycle. It is disjoint from the cycle and gives the required Hamiltonian 3-factor. Thus selecting d/2 decomposed cycles works for every m, not just odd m.

## High distances by complementing sparse factors

Apply the same decomposition to omit t/2 cycles if t is even. For odd t, omit (t-1)/2 cycles and a maximum matching in one additional cycle. The removed graph has degrees t at all but possibly one vertex, where its degree is t-1, so the remaining minimum degree is d and the number of reports is ceil(dN/2).

For any cut with smaller side of size k, the unpruned line graph has cut size at least m k(1-k/N). The Laplacian gap m follows from the unsigned incidence matrix C: CC^T=(m-2)I+J, and C^T C=2I+A(L(K_m)). At most tk edges cross that cut in the removed graph. Separately, simple graphs of minimum degree d have cut at least k(d-k+1), which is at least d for 1<=k<=d. For k>=d+1, the first bound is at least (m/2-t)k>=d when t<=floor(m/2)-1.

For odd m>=11 and t=(m-1)/2, use the stronger concave bound k[m(1-k/N)-t] on [d+1,N/2]. Its value at N/2 is N/4>=d; at d+1 the second factor equals (m-5)/2+2/(m-1)>=1. Thus the extra value d also works.

Beyond the proved odd bands a sparse-factor deletion need not be certified by this spectral inequality. No optimality claim for those distances is made.

## Replay

The following builds a Hamilton cycle by ordinary Euler transitions (for even m, insert the missing matching into an Euler circuit of K_m minus it), then factors the leftover even-regular graph by bipartite matchings of a balanced Euler orientation. As the proof needs only regular omitted factors, it need not implement the much longer Hamilton decomposition. It directly certifies the high-distance banks by global min-cut at m=3..16.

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
function test(m){
 const E=[],n=m*(m-1)/2, idx=new Map(), key=(i,j)=>Math.min(i,j)*m+Math.max(i,j);
 for(let i=0;i<m;i++)for(let j=i+1;j<m;j++)idx.set(key(i,j),E.push([i,j])-1);
 const L=[];
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(E[i].some(u=>E[j].includes(u)))L.push([i,j]);
 const removed=(i,j)=>m%2===0&&Math.min(i,j)%2===0&&Math.abs(i-j)===1;
 const [T]=euler(m,E.filter(([i,j])=>!removed(i,j))), H=[], done=new Set();
 for(let i=0;i<T.length-1;i++){const v=T[i];if(m%2===0&&v%2===0&&!done.has(v)){done.add(v);H.push(idx.get(key(v,v+1)));}H.push(idx.get(key(v,T[i+1])));}
 if(new Set(H).size!==n||H.length!==n)throw Error("Hamilton cycle");
 const hkey=(i,j)=>Math.min(i,j)*n+Math.max(i,j);
 const Hkeys=new Set(H.map((u,i)=>hkey(u,H[(i+1)%n])));
 if(L.filter(([u,v])=>Hkeys.has(hkey(u,v))).length!==n)throw Error("bad Hamilton transitions");
 const dir=Array.from({length:n},()=>new Set());
 for(const T of euler(n,L.filter(([u,v])=>!Hkeys.has(hkey(u,v)))))for(let k=0;k<T.length-1;k++)dir[T[k]].add(T[k+1]);
 const fac=[];
 while(dir.some(s=>s.size)){
   const M=Array(n).fill(-1);
   function aug(v,seen){for(const u of dir[v])if(!seen.has(u)){seen.add(u);if(M[u]<0||aug(M[u],seen)){M[u]=v;return true;}}return false;}
   for(let v=0;v<n;v++)if(!aug(v,new Set()))throw Error("missing factor");
   fac.push(M.map((v,u)=>[v,u]));M.forEach((v,u)=>dir[v].delete(u));
 }
 const out=[];
 for(let t=0;t<=Math.floor(m/2)-(m>=11&&m%2===1?0:1);t++){
   const d=2*(m-2)-t, omit=fac.slice(0,t>>1).flat();
   if(t&1)for(let j=0;j+1<n;j+=2)omit.push([H[j],H[j+1]]);
   const keys=new Set(omit.map(([u,v])=>hkey(u,v))), F=L.filter(([u,v])=>!keys.has(hkey(u,v)));
   if(F.length!==Math.ceil(d*n/2)||mincut(n,F)!==d)throw Error([m,t,d]);
   out.push(d);
 }
 return out;
}
console.log(Array.from({length:14},(_,i)=>[i+3,test(i+3)]));
```
