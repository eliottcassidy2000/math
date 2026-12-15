# An arity-independent one-extra-hole verifier with moving endpoint holes

This extends [Riemann's equality-of-endpoint-holes verifier](https://github.com/eliottcassidy2000/math/blob/4d3734a4a022e50174878081751216a7951f135a/research/gilbreath-near-sharp-one-extra-hole-fpt-paths.md). The endpoints each have H=c+h holes, with c common and h exclusive on each side; the exclusive sets may differ arbitrarily. For k≥3 switches and a site bank of size c+2h+k+s, test whether every proper mixture exposes at least H+1 holes. There is a **2^(4s+2) poly(input size)** verifier, independent of both h and owner arity, returning a violating mixture if there is one.

The change is to use **undirected degree** of the ordinary transfer graph. The exclusive endpoint sites may add large unary costs and entirely change the indegree/outdegree split, but they cannot create a budget for undirected branching.

## Degree accounting

Write each site's old and new owner sets as (A,B); it is visible at mixture S iff A⊆S and B∩S=∅. Precheck the singleton and co-singleton mixtures. If any fails, return it. If k≤2s+2, use brute force within the bound. Otherwise [the two-layer loss inequality](https://github.com/eliottcassidy2000/math/blob/43d8bda5cf5725a71261df845b5f7c843141b6d1/research/gilbreath-moving-hole-near-sharp-cut-verifier.md) forces every endpoint hole into the bank and gives at most 2s exceptional sites. A nonexceptional interior site is an arrow from its old owner to its new owner. Let e_I be the number of exceptional interior sites and d_i the undirected multidegree of switch i from all ordinary interior arrows. There are k+s−e_I ordinary interior arrows.

For switch i, add the observed hole counts at its singleton and its co-singleton. The c common holes contribute 2c. Each exclusive site contributes **at most one** to this pair, even with unbounded arity: for an old-exclusive hole the nonempty new owner set cannot avoid both complementary mixtures. The same reasoning for the nonempty old owner set gives at most one on the new-exclusive side. Thus all endpoint sites contribute at most 2H. Ordinary interior arrows contribute exactly d_i, while let z_i count contributions from exceptional interior sites. Passing the tests gives d_i+z_i≥2. Each exceptional interior site contributes at most one across all singletons and at most one across all co-singletons, so Σ z_i≤2e_I. Therefore
```
Σ_i (d_i−2)_+ = 2(s−e_I) + Σ_i (2−d_i)_+ ≤ 2s.
```
In particular guess only the truth assignments of the at most 2s switches of undirected degree at least three. This costs 2^(2s) branches, not h-dependent branches.

## A path DP with weighted arrows and owner packets

After pinning those switches, the ordinary undirected graph consists of paths, cycles, or isolated vertices. Parallel arrows can be grouped as a weighted transition between two vertices. Ordinary exclusive sites are unary terms (owner on or off); edges to pins are unary as well. Arrows between pins contribute their actual fixed costs. We do **not** insist that the ordinary cut be empty.

An exceptional site gets one bit telling us whether some owner literal has already blocked its visibility. In the vertex traversal, a zero blocks each exceptional site naming that vertex as old owner, and a one blocks each naming it as new owner. A site with a shared owner always becomes blocked by the end. Two more bits record whether both truth values have appeared, to exclude the two endpoint mixtures. Maintain the minimum ordinary cut cost for each accumulated mask and the current last truth value. On a cycle, initialize its first bit both ways and pay for its closing edge before merging those two runs. Carry the **global** mask forward through successive components, so no quadratic convolution of mask tables is needed.

At the end, add c and the number of unblocked exceptional sites. The strict threshold H+1 is tested on masks with both truth values present. Keeping a predecessor along the minimum-cost transitions gives a violating mixture. There are at most 2^(2s+2) masks per guess and polynomial work per mask, including all owner memberships. The verifier is for one extra hole; at higher target H+r the remaining degree can be 2r rather than two, so this path argument does not extend automatically.

## Replay

The verifier is compared to brute-force mixtures on 1,298 banks, including banks with different original endpoint holes and split high-arity sites. This is a finite owner-certificate theorem; it does not realize any signature by actual prime residues.

```js
const bit=i=>1n<<BigInt(i),has=(v,i)=>Boolean(v&bit(i));
const idx=b=>b.toString(2).length-1, singleton=x=>x>0n&&!(x&(x-1n));
const count=x=>{let n=0;for(;x;x&=x-1n)n++;return n};
const visible=([a,b],x)=>(x&a)===a&&!(x&b);
const holes=(bank,x)=>bank.reduce((n,w)=>n+Number(visible(w,x)),0);
function brute(k,bank,t){for(let x=1n;x<bit(k)-1n;x++)if(holes(bank,x)<t)return x;return null}
function fast(k,bank,c,h){
 const t=c+h+1,s=bank.length-c-2*h-k,all=bit(k)-1n;
 for(let i=0;i<k;i++)for(const x of [bit(i),all^bit(i)])if(holes(bank,x)<t)return x;
 if(k<=2*s+2)return brute(k,bank,t);
 const ends=[bank.filter(([a,b])=>!a&&!b).length,bank.filter(([a,b])=>!a&&b).length,bank.filter(([a,b])=>a&&!b).length];
 if(String(ends)!==String([c,h,h]))throw Error("omission bound");
 const exc=[],ua=Array.from({length:k},()=>[0,0]),deg=Array(k).fill(0),edges=[];
 for(const [a,b] of bank){
   if((a&b)||a&&!singleton(a)||b&&!singleton(b)){exc.push([a,b]);continue;}
   if(!a&&b)ua[idx(b)][0]++;
   if(a&&!b)ua[idx(a)][1]++;
   if(a&&b){const [u,v]=[idx(a),idx(b)];deg[u]++;deg[v]++;edges.push([u,v]);}
 }
 const B=deg.flatMap((d,i)=>d>2?[i]:[]),IS=new Set(B);
 if(B.length>2*s||exc.length>2*s)throw Error("budget");
 const e=exc.length,maskAll=bit(e)-1n,flags=bit(e)|bit(e+1);
 const mark=Array.from({length:k},(_,i)=>[0,1].map(b=>{
  let z=bit(e+b);for(let j=0;j<e;j++)if(has(exc[j][b],i))z|=bit(j);return z;
 }));
 const adj=Array.from({length:k},()=>new Set()),C=Array.from({length:k},()=>Array(k).fill(0));
 for(const [u,v] of edges){C[u][v]++;if(!IS.has(u)&&!IS.has(v)){adj[u].add(v);adj[v].add(u);}}
 const parts=[],seen=new Set(B),edge=(i,b,j,d)=>b>d?C[i][j]:d>b?C[j][i]:0;
 function walk(i,loop){const seq=[];while(i!==undefined){seen.add(i);seq.push(i);i=[...adj[i]].find(j=>!seen.has(j));}parts.push([seq,loop]);}
 for(let i=0;i<k;i++)if(!seen.has(i)&&adj[i].size<=1)walk(i,false);
 for(let i=0;i<k;i++)if(!seen.has(i))walk(i,true);
 const put=(M,key,z,w)=>{if(!M.has(key)||M.get(key)[0]>z)M.set(key,[z,w])};
 function test(W){
   let u=0n,start=0;
   for(const i of B){const x=Number(has(W,i));u|=mark[i][x];start+=ua[i][x];}
   for(const [a,b] of edges)if(IS.has(a)&&IS.has(b)&&has(W,a)&&!has(W,b))start++;
   const UU=ua.map(a=>a.slice());
   for(const [a,b] of edges){
     if(IS.has(a)&&!IS.has(b)&&has(W,a))UU[b][0]++;
     if(!IS.has(a)&&IS.has(b)&&!has(W,b))UU[a][1]++;
   }
   let dp=new Map([[u,[start,W]]]);
   for(const [seq,loop] of parts){
    const next=new Map();
    for(const first of [0,1]){
      let T=[new Map(),new Map()], i=seq[0];
      for(const [z,[val,w]] of dp)put(T[first],z|mark[i][first],val+UU[i][first],w|(first?bit(i):0n));
      for(let j=1;j<seq.length;j++){
       const U=[new Map(),new Map()],l=seq[j-1];i=seq[j];
       for(const b of [0,1])for(const [z,[val,w]] of T[b])for(const d of [0,1])
        put(U[d],z|mark[i][d],val+UU[i][d]+edge(l,b,i,d),w|(d?bit(i):0n));
       T=U;
      }
      for(const b of [0,1])for(const [z,[val,w]] of T[b])put(next,z,val+(loop?edge(seq.at(-1),b,seq[0],first):0),w);
    }
    dp=next;
   }
   for(const [z,[val,w]] of dp)if((z&flags)===flags&&c+val+e-count(z&maskAll)<t)return w;
   return null;
 }
 function rec(i,W){return i===B.length?test(W):rec(i+1,W)??rec(i+1,W|bit(B[i]));}
 return rec(0,0n);
}
let seed=408183,checks=0;
function draw(k){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return (seed>>>8)%k;}
function run(k,S,c,h){const a=fast(k,S,c,h),b=brute(k,S,c+h+1);if((a===null)!==(b===null)||a!==null&&holes(S,a)>=c+h+1)throw Error("wrong witness");checks++;}
for(let k=3;k<=10;k++)for(let j=0;j<160;j++){
 const h=draw(3*k),c=draw(3),S=Array.from({length:k},(_,i)=>[bit(i),bit((i+1)%k)]);
 for(let i=0;i<c;i++)S.push([0n,0n]);
 for(let i=0;i<h;i++){const x=bit(draw(k));S.push([0n,x],[j%3===0?bit(draw(k)):x,0n]);}
 for(let q=0;q<j%3;q++){
   const i=draw(S.length),[a,b]=S[i],x=bit(draw(k));
   if(!(x&(a|b))&&(a||b))S.splice(i,1,[a|x,b],[a,b|x]);
 }
 if(j%8===0){const z=S.findIndex(([a,b])=>a&&b);if(z>=0)S[z]=[bit(draw(k)),bit(draw(k))];}
 run(k,S,c,h);
}
for(let k=6;k<15;k++){
 const S=Array.from({length:k-1},(_,i)=>[bit(i),bit(i+1)]);
 S.push([bit(0),bit(k-1)],[0n,bit(0)],[bit(k-1),0n]);
 run(k,S,0,1);
 S.splice(1,1,[bit(1)|bit(k-1),bit(2)],[bit(1),bit(2)|bit(k-1)]);run(k,S,0,1);
}

if(checks!==1298)throw Error(String(checks));
```
