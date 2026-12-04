# Cycle-cover audit, two-chord criterion, and two-square tail refinement

Companion to [the path classification and marked-edge work](README.md).

## What can be prescribed

For a new vertex n≥33 and any edge n–v, open a Q_(n−1) necklace at v, then prepend n. Thus at **birth** every marked Lemoine edge can be the *first edge*, not merely some edge, of a spanning path. This does not create the arithmetic edge.

On cycle support: every edge occurs in a necklace at 35, 37 and every order from 39 through 200. The only exceptional orders in 32–200 are 32,33,34,36,38, with unused sets in the main note. The accompanying replay chooses a cycle for each still-uncovered edge. Independently reran orders 45–200 and verified 4,802 literal cycle witnesses by degree and connectedness; every edge was covered. Orders 32–44 were independently enumerated by the vertex-DFS census.

Two prescribed necklace chords give a useful exact local rule. For disjoint chords, a spanning path using only the necklace and those chords exists iff there is a necklace edge between their endpoint sets. Three cuts must free four endpoints, so one cut must hit two. Conversely cut the connecting edge, then cut just before the earlier other endpoint and just after the later other endpoint in the resulting linear order. The two chords concatenate the three pieces. For chords sharing an apex, remove both necklace edges at the apex. The last cut must join the two outer endpoints; opening there gives the required path by using the apex as a bridge. At Q_32 all 46 individual edges are usable on spanning paths, but only 1020 of the 1035 pairs occur in the 392 unoriented paths. Of the 15 missing pairs, 13 pair 7–9 with another off-necklace chord; the other two are (1–3,5–20) and (4–5,5–20). This is an actual obstruction to combining marks, even though no individual mark is missing.

## Stronger two-cycle height cap

Put \(r(m)=\sum_{a\mid m}\chi_4(a)\). For the two-cycle quartic, odd primes 3 modulo 4 never divide either quadratic and the count of roots modulo 4 is zero. Away from 5, each prime 1 modulo 4 contributes at most four roots by Hensel. At 5 there is a bounded factor as in the main note. Thus \(\rho_2(s^2)\ll(r*r)(s)\), where * is Dirichlet convolution. At p≡1 mod 4 the prime exponent j≥1 has \((r*r)(p^j)=\binom{j+3}{3}\ge4\). The sum of r to T is O(T) by the elementary two-square lattice count; convolution then has sum O(T log(2T)). This sharpens the root-class bound to
\[
O\!\left(X^{1/4}\frac{\log(2S)}{\sqrt S}+T\log(2T)\right)
\]
for witnesses with \(S<s\le T,\ d\le X\). Taking \(T=X^{1/4}/\log^2(2X)\) gives 85.5332% negative in the growing-cap limit. The first rail retains the log-four denominator and 62.8577%. The counts have the same limits on d admitting a witness with \(k\le d^{3/8}/\log(2d)\) on the two-cycle rail or \(k\le d^{3/8}/\log^2(2d)\) on the fixed-point rail: every fixed s is eventually allowed and the index cuts imply the corresponding square-part bounds up to constants. A bound for d with all representations outside these cuts is still missing.

## Cycle replay

Run cover(n,true) on each n. For every packed witness, use graph(n).edges to unpack, check n edges and one connected degree-two graph, and take the union. For n=45..200 the independent run used 4,802 witnesses.

```js
function graph(n){const edges=[],adj=Array.from({length:n+1},()=>[]);for(let a=1;a<=n;a++)for(let b=a+1;b<=n;b++)if(Number.isInteger(Math.sqrt(a+b))){const j=edges.length;edges.push([a,b]);adj[a].push(j);adj[b].push(j);}return {edges,adj};}
function solve(n,cycle) {
 const {edges,adj}=graph(n);if(!cycle){for(let u=1;u<=n;u++){const j=edges.length;edges.push([u,0]);adj[u].push(j);(adj[0]??=[]).push(j);}}
 const acc=new Uint32Array(edges.length);let count=0,calls=0,first=null;
 function dfs(s){
   ++calls;
   let changed=true;
   while(changed){changed=false;for(const a of adj.slice(cycle?1:0))if(a){let yes=0,und=[];for(const j of a){if(s[j]===1)yes++;else if(!s[j])und.push(j);}
      if(yes>2||yes+und.length<2)return;
      if(und.length&&(yes===2||yes+und.length===2)){for(const j of und)s[j]=(yes===2?-1:1);changed=true;}
   }}
   const parent=Array.from({length:n+1},(_,i)=>i),size=Array(n+1).fill(1);
   const root=x=>{while(parent[x]!==x)x=parent[x];return x;};
   for(let j=0;j<edges.length;j++)if(s[j]===1){const [u,v]=edges[j].map(root);
     if(u===v){if(size[u]!==n+(!cycle))return;count++;for(let k=0;k<s.length;k++)if(s[k]===1)acc[k]++;if(!first)first=edges.filter((_,k)=>s[k]===1);return;}
     parent[u]=v;size[v]+=size[u];
   }
   let terms,min=Infinity,need=0;
   for(const a of adj)if(a){const u=a.filter(j=>!s[j]);if(!u.length)continue;
      const r=2-a.filter(j=>s[j]===1).length;const ways=r===1?u.length:u.length*(u.length-1)/2;
      if(ways<min){min=ways;terms=u;need=r;}
   }
   if(!terms)return;
   for(let i=0;i<terms.length;i++)for(let j=(need===1?terms.length:i+1);j<terms.length+(need===1);j++){
     const t=s.slice();for(const q of terms)t[q]=-1;t[terms[i]]=1;if(need===2)t[terms[j]]=1;dfs(t);
   }
 }
 dfs(new Int8Array(edges.length));
 const original=edges.map((e,i)=>({e,f:acc[i]})).filter(x=>x.e[1]>0);
 return {n,en:original.length,count,calls,unused:original.filter(o=>!o.f).map(o=>o.e),forced:count?original.filter(o=>o.f===count).map(o=>o.e):[],first};
}

function cover(n,cycle) {
 const {edges,adj}=graph(n);if(!cycle){for(let u=1;u<=n;u++){const j=edges.length;edges.push([u,0]);adj[u].push(j);(adj[0]??=[]).push(j);}}
 const acc=new Uint32Array(edges.length);let count=0,calls=0,first=null;let sample;const packed=[];
 function dfs(s){
   ++calls;if(sample)return;
   let changed=true;
   while(changed){changed=false;for(const a of adj.slice(cycle?1:0))if(a){let yes=0,und=[];for(const j of a){if(s[j]===1)yes++;else if(!s[j])und.push(j);}
      if(yes>2||yes+und.length<2)return;
      if(und.length&&(yes===2||yes+und.length===2)){for(const j of und)s[j]=(yes===2?-1:1);changed=true;}
   }}
   const parent=Array.from({length:n+1},(_,i)=>i),size=Array(n+1).fill(1);
   const root=x=>{while(parent[x]!==x)x=parent[x];return x;};
   for(let j=0;j<edges.length;j++)if(s[j]===1){const [u,v]=edges[j].map(root);
     if(u===v){if(size[u]!==n+(!cycle))return;count++;sample=s.slice();const cert=[];for(let k=0;k<s.length;k++)if(s[k]===1){acc[k]++;cert.push(k);}packed.push(cert);if(!first)first=edges.filter((_,k)=>s[k]===1);return;}
     parent[u]=v;size[v]+=size[u];
   }
   let terms,min=Infinity,need=0;
   for(const a of adj)if(a){const u=a.filter(j=>!s[j]);if(!u.length)continue;
      const r=2-a.filter(j=>s[j]===1).length;const ways=r===1?u.length:u.length*(u.length-1)/2;
      if(ways<min){min=ways;terms=u;need=r;}
   }
   if(!terms)return;
   for(let i=0;i<terms.length;i++)for(let j=(need===1?terms.length:i+1);j<terms.length+(need===1);j++){
     const t=s.slice();for(const q of terms)t[q]=-1;t[terms[i]]=1;if(need===2)t[terms[j]]=1;dfs(t);if(sample)return;
   }
 }
 for(let j=0;j<edges.length;j++)if(!acc[j]){sample=null;const s=new Int8Array(edges.length);s[j]=1;dfs(s);}
 const original=edges.map((e,i)=>({e,f:acc[i]})).filter(x=>x.e[1]>0);
 return {packed,n,en:original.length,count,calls,unused:original.filter(o=>!o.f).map(o=>o.e),forced:count?original.filter(o=>o.f===count).map(o=>o.e):[],first};
}
```
