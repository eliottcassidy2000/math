# Whole-wheel potentials for first-hit density, with exact cycle witnesses

The [local composition tests](https://github.com/eliottcassidy2000/math/blob/e9f735b80dc3f9dc514b6d26e76e931b38e1c9fb/research/gilbreath-first-hit-spatial-density-longer-wheel-blocks.md) constrain short blocks of successive spacings. Here the state retains a *common* prime-value residue for the whole word. This joins the local tests without assuming that separate witnesses have compatible residues. It uses the same positive-depth convention: D^j x_i<=1 for 1<=j<d, and D^d x_i>1. No limit on the number of long gaps.

Let N be the number of half-gap entries in a prime block all of whose primes are >13, and M the number of fully contained first-hit marks at depth d. The following bounds have explicit constants; negative N-d can be replaced by zero.

| Ordinary cap | Depth | Certified bound |
|---:|---:|:---|
| 10 | 4 | 8M <= N-4+19 |
| 12 | 4 | 6M <= N-4+35 |
| 14 | 4 | 5M <= N-4+39 |
| 10 | 5 | 8M <= N-5+16 |
| 12 | 5 | 6M <= N-5+16 |
| 14 | 5 | 5M <= N-5+27 |

These hold simultaneously with the prior short-block bounds and the cheaper-wheel bounds below; take the minimum at any particular N. The larger wheel forbids arbitrarily long blocks altogether, so these inequalities should be read with the stated additive constants, not as positive limiting densities on actual primes.

On the wheel of only 3,5,7,11 (modulus 1155), ordinary cap 14 does admit indefinitely long tapes. The exact maximum cycle densities are **68/281** at depth 4 and **20/87** at depth 5. Explicit upper bounds there are 281M<=68(N-4)+508 and 87M<=20(N-5)+147. Tight directed cycles prove equality of the limiting densities *on this wheel*. They do not claim periodic actual prime blocks.

## The certificate

Use the current prime times the inverse of 2 modulo the odd wheel W, so transition by half-gap g adds g mod W. A state stores that residue and the d immediately preceding half-gaps. Every historical prime residue in the state must be coprime to W. An edge appends one half-gap, verifies the next residue, and carries w=1 exactly when its newly completed window is first hot at depth d. Thus a block with N>=d follows N-d edges and its mark total is their summed weights.

For ratio p/q find integer potentials D satisfying q·w-p<=D(v)-D(u) on each directed edge. The replay checks every inequality; summation telescopes, and a nonnegative potential bounded by B gives qM<=p(N-d)+B. Conversely an all-tight directed cycle has average p/q. For the cap-14 small-wheel rows, removing zero-indegree vertices of the tight-edge graph leaves a nonempty graph, which proves a directed cycle and hence sharpness. The common residue is the same across every joined block, rather than being chosen separately in each window.

```js
function setup(W,C,d){
const gcd=(a,b)=>b?gcd(b,a%b):a, R=C**d, list=[],key=new Map();
const ok=Array.from({length:W},(_,i)=>gcd(i,W)===1);
function hist(u,j,k){if(j===d){key.set(u*R+k,list.length);list.push([u,k]);return;}for(let g=1;g<=C;g++){const v=(u+g)%W;if(ok[v])hist(v,j+1,k*C+g-1);}}
for(let u=0;u<W;u++)if(ok[u])hist(u,0,0);
const weights=[];for(let k=0;k<R;k++)for(let g=1;g<=C;g++){let a=Array(d+1);a[d]=g;let x=k;for(let j=d-1;j>=0;j--){a[j]=(x%C)+1;x=Math.floor(x/C);}let yes=true;for(let h=1;h<=d&&yes;h++){a=a.slice(1).map((z,j)=>Math.abs(z-a[j]));yes=(a[0]>1)===(h===d);}weights.push(yes?1:0);}
return list.map(([u,k])=>{const ed=[];for(let g=1;g<=C;g++){const v=key.get(((u+g)%W)*R+(k*C+g-1)%R);if(v!==undefined)ed.push([v,weights[k*C+g-1]]);}return ed;});
}

// Relax integer potentials until every directed edge passes.
// A finite step cap ensures a bad input theorem cannot loop silently.
function check(W,C,d,p,q,B,sharp){
 const G=setup(W,C,d),n=G.length,D=new Int32Array(n),inq=new Uint8Array(n),
       Q=new Uint32Array(n+1);
 for(let i=0;i<n;i++){Q[i]=i;inq[i]=1;}
 let h=0,t=n,steps=0;
 while(h!==t){
  const u=Q[h];h=(h+1)%(n+1);inq[u]=0;
  for(const [v,w] of G[u]){
   const y=D[u]+q*w-p;if(y<=D[v])continue;if(y>B)throw Error("budget");
   D[v]=y;if(!inq[v]){Q[t]=v;t=(t+1)%(n+1);inq[v]=1;}
  }
  if(++steps>5000000)throw Error("not certified");
 }
 if(D.reduce((a,b)=>Math.max(a,b),0)!==B)throw Error("max");
 const indeg=new Int32Array(n),tight=i=>G[i].filter(([v,w])=>D[v]===D[i]+q*w-p);
 for(let u=0;u<n;u++)for(const [v,w] of G[u]){
  if(D[v]<D[u]+q*w-p)throw Error("not a potential");
  if(D[v]===D[u]+q*w-p)indeg[v]++;
 }
 if(sharp){
  let K=[];for(let i=0;i<n;i++)if(!indeg[i])K.push(i);
  for(let j=0;j<K.length;j++)for(const [v] of tight(K[j]))if(--indeg[v]===0)K.push(v);
  if(K.length===n)throw Error("no tight cycle");
 }
}
for(const row of [
 [15015,5,4,1,8,19,false],[15015,6,4,1,6,35,false],[15015,7,4,1,5,39,false],
 [15015,5,5,1,8,16,false],[15015,6,5,1,6,16,false],[15015,7,5,1,5,27,false],
 [1155,7,4,68,281,508,true],[1155,7,5,20,87,147,true]
])check(...row);

```
