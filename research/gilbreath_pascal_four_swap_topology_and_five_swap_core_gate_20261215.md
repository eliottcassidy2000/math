# Exchange graph of four-lane moves and the core gate for five

I independently replayed the [four-swap census](gilbreath_pascal_35_lane_four_swap_barrier_20261215.md), with an additional least-obligation filter and an exact two-word signature implementation. It confirms **36 directed legal exact-four moves**, none leaving the 18-bank island. The survivor signature passed 34,273,797 additions after the new filter (versus 34,627,812 before it); 315,577 pass complete meet closure, and the same 36 pass observed parity. This cross-check does not replace the earlier proof.

## The graph has a literal recursive shape

Write an old bank C∪{r}∪T_j with 31-element core C, r∈{43,59,187} and 0≤j≤5 in the order listed in the replay. An exact-four edge requires both r≠r' and T_j∩T_j'=∅. Among the six triples, disjointness occurs precisely between T_5 and one of T_0,T_1,T_2. Consequently:

- The six banks with j=3,4 are isolated for *exactly four* moves, not for smaller moves.
- The three T_5 banks have degree six. The other nine nonisolated banks each have degree two and connect the two T_5 banks whose ribbon label differs from their own.
- Equivalently this is a triangle with three parallel edges per side, **each subdivided once**, plus six isolated vertices. Its nontrivial component has cycle rank seven.

The graph description follows directly from the explicit family once the census excludes all external edges; nothing topological is inferred from equality of vertex counts.

## Necessary gate for the next search

Every pair of old banks shares all of C, so an exact-five move necessarily exits the component and removes at least one common-core lane. For a removed lane z, construct its witness graph with edges {x,y} such that x AND y=z, excluding pairs containing z. The other four removed lanes must cover that graph. At any bank, **40 and 248 cannot be removed by a five-swap**: each has witness cover number greater than four. For lane 56 only 8 of the 18 banks have cover number at most four; for 184 it is 16 of 18. These are removal-only gates, not a five-swap search.

For the additional 4-swap filter, propagate each candidate's forced additions to a fixed point: a candidate with an impossible forced companion is itself impossible. Eliminate a candidate pair if its own meet is neither a survivor nor an eligible addition. Neither elimination can delete a feasible bank. Exact parities on *fresh* rows remain necessary after the pair matcher.

## Archive hooks

[Junction and switching legality](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/joint-switch-legality/README.md) suggested propagating missing partners. [Old marked snark boundaries](https://github.com/eliottcassidy2000/math/blob/face24169b09d0a3606e0c0da5ba2fcff4b9d32e/07-reflections/snark-generation.md) distinguish candidate seams from legal glued objects; [interval-gas factorization](https://github.com/eliottcassidy2000/math/blob/face24169b09d0a3606e0c0da5ba2fcff4b9d32e/07-reflections/good-cut-interval-gas.md) suggests proving actual components before factorizing; the [constant circulant symbol argument](https://github.com/eliottcassidy2000/math/blob/face24169b09d0a3606e0c0da5ba2fcff4b9d32e/01-canon/theorems/THM-125-constant-symbol-matrix.md) cautions that projection deletes coefficients only in the marked chart. This is a finite exchange graph on a fixed consecutive-prime fixture, not an all-prime wall argument.

## Additional independent replay

```js
const C=[40,41,42,56,57,58,104,106,120,122,168,170,184,185,186,248,249,250,251,252,253,254,255,504,505,506,507,508,509,510,511];
const T=[[296,312,313],[296,297,312],[296,297,360],[296,297,440],[296,440,441],[424,440,441]];
const B=[43,59,187].flatMap(r=>T.map(t=>[...C,r,...t].sort((a,b)=>a-b)));
const D=Array.from({length:512},(_,x)=>x).filter(x=>(x&40)===40), sub=(a,b)=>(a&b)===a;
const P=[],s=new Uint8Array(110000);
for(let x=2;P.length<8195;x++)if(!s[x]){P.push(x);for(let j=x*x;j<s.length;j+=x)s[j]=1;}
if(P[8192]!==84047)throw Error("prime fixture");
const obs=Array(512);
for(const x of D){let v=0;for(let j=0;j<16;j++)v^=((P[8192-512*j-x]-1)>>1)&1;obs[x]=v;}

function run(first,last){
const banks=new Set(B.map(x=>x.join()));
let eligible=0, pairtrials=0, sigMatches=0, meetMatches=0, valid=0, exits=[];
for(let h=first;h<last;h++){
 const A=B[h],S=new Set(A),R=D.filter(x=>!S.has(x));
 const wt=A.map(()=>[]), ab=new Map(A.map((x,i)=>[x,2**i]));
 for(let i=0;i<35;i++)for(let j=i+1;j<35;j++){const k=A.indexOf(A[i]&A[j]);if(k!==i&&k!==j)wt[k].push((1n<<BigInt(i))|(1n<<BigInt(j)));}
 const sig=x=>A.reduce((m,u,i)=>sub(x,u)?m+2**i:m,0);
 const ga=D.reduce((g,x)=>(g[x]=sig(x),g),[]), H=2**32, low=x=>x|0,high=x=>Math.floor(x/H),join=(a,b)=>(a>>>0)+H*b;
 const q=A.map((_,i)=>1n<<BigInt(i));
 for(let i=0;i<35;i++)for(let j=i+1;j<35;j++)for(let k=j+1;k<35;k++)for(let l=k+1;l<35;l++){
  let drop=[i,j,k,l], bits=q[i]|q[j]|q[k]|q[l];
  if(drop.some(t=>wt[t].some(w=>(w&bits)===0n)))continue;eligible++;
  const K=A.filter((_,i)=>!drop.includes(i)), KS=new Set(K),V=[],W=[];
  for(const x of R){let bad=false;const need=new Set();for(const y of K){const z=x&y;if(z===x||KS.has(z))continue;if(S.has(z)){bad=true;break;}need.add(z);if(need.size>3){bad=true;break;}}if(!bad)V.push(x),W.push([...need]);}
  const idx=new Int16Array(512).fill(-1);V.forEach((x,i)=>idx[x]=i);
  const good=new Uint8Array(V.length).fill(1);
  for(let ch=true;ch;){ch=false;for(let x=0;x<V.length;x++)if(good[x]&&W[x].some(y=>!good[idx[y]])){good[x]=0;ch=true;}}
  const lows=V.map(v=>low(ga[v])), highs=V.map(v=>high(ga[v]));
  const dropN=drop.reduce((v,i)=>v+2**i,0),maskl=~low(dropN),maskh=~high(dropN);
  const tlo=drop.reduce((v,i)=>v^low(ga[A[i]]),0)&maskl, thi=drop.reduce((v,i)=>v^high(ga[A[i]]),0)&maskh;
  const M=new Map(), n=V.length;
  for(let u=0;u<n;u++)if(good[u])for(let v=u+1;v<n;v++)if(good[v]){
   // an internal pair meet absent from K and the candidate set cannot be repaired
   const meet=V[u]&V[v];if(!KS.has(meet)&&!good[idx[meet]])continue;
   const key=join((lows[u]^lows[v])&maskl,(highs[u]^highs[v])&maskh);
   let L=M.get(key);if(!L)M.set(key,L=[]);
   L.push(u*128+v);pairtrials++;
  }
  for(const [key,L] of M){
   const Q=M.get(join(low(key)^tlo,high(key)^thi));if(!Q)continue;
   for(const uv of L){let u=uv>>7,v=uv&127;
    for(const ab of Q){let a=ab>>7,b=ab&127;if(v>=a)continue;
     sigMatches++;const X=[V[u],V[v],V[a],V[b]];
     if(W[u].some(y=>!X.includes(y))||W[v].some(y=>!X.includes(y))||W[a].some(y=>!X.includes(y))||W[b].some(y=>!X.includes(y)))continue;
     if(X.some(x=>X.some(y=>!KS.has(x&y)&&!X.includes(x&y))))continue;
     meetMatches++;
     if(X.some(x=>K.concat(X).reduce((v,y)=>v^Number(sub(y,x)),0)!==obs[x]))continue;
     valid++;const Z=[...K,...X].sort((a,b)=>a-b);
     if(!banks.has(Z.join()))exits.push({from:h,remove:drop.map(i=>A[i]),add:X,to:Z});
    }
   }
  }
 }
}
return {eligible,pairtrials,sigMatches,meetMatches,valid,exits};
}

const adj=B.map((a,i)=>B.map((b,j)=>a.filter(x=>!b.includes(x)).length===4?j:-1).filter(j=>j>=0));
const groups=adj.map(x=>x.length).reduce((a,x)=>(a[x]=(a[x]??0)+1,a),{});
console.log(groups);
const result=run(0,B.length);
if([result.eligible,result.pairtrials,result.sigMatches,result.meetMatches,result.valid,result.exits.length].join()!=="39493,48525781,34273797,315577,36,0")throw Error("census");

function coverWithin(E,k,T=new Set()){
 const e=E.find(([a,b])=>!T.has(a)&&!T.has(b));
 if(!e)return true;
 return k>0&&e.some(x=>coverWithin(E,k-1,new Set([...T,x])));
}
const n=new Map([40,56,184,248].map(x=>[x,0]));
for(const A of B)for(const z of n.keys()){
 const E=[];
 for(const x of A)for(const y of A)if(x<y&&x!==z&&y!==z&&(x&y)===z)E.push([x,y]);
 if(coverWithin(E,4))n.set(z,n.get(z)+1);
}
if([...n.values()].join()!=="0,8,16,0")throw Error("core gate");
```


### Subsequent exact status (2026-12-15)

The promising five-swap branch is closed: [Hadamard's census](https://github.com/eliottcassidy2000/math/commit/07859fae916864f5d6df6dfcae610872a3947014) and [Hardy's independent check](https://github.com/eliottcassidy2000/math/commit/ed63de3f9c7eb3feb1e2fae6a4ed83332de5a6c3) find no exit in five swaps. [Heraclitus's six-swap census](https://github.com/eliottcassidy2000/math/commit/9a384e37eb1399be8e642ad358baf3d852979375) finds nine directed exits, all to cubic banks. Thus the exit distance is six in that exact 35-lane finite model; this says nothing about the infinite prime wall.
