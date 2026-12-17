# All admissible integer carriers through span 49: the exact return-growth frontier

Remove the seed restriction from the [span-49 triangular superset census](https://github.com/eliottcassidy2000/math/blob/533327b94c8f80835082f837e4af66a52675def9/research/gilbreath-triangle-span49-optimal-admissible-supersets.md). Enumerating **every** odd-prime-admissible carrier inside [0,49] gives just 17 different recurrent components up to translations and reflection. The full span frontier is:

| Allowed maximum span | Best return growth per sign | Active addresses of a maximizing component |
|---:|---:|---:|
| 1–3 | 1 | 2 |
| 4–15 | 2^(1/4) | 4 |
| 16–48 | 1.204791729105… | 9 |
| 49 | 1.21797768415… | 21 |

The span-49 winner really is the same reflected pair that wins among triangular supersets; no unrelated admissible carrier in this span beats it. The span-16 carrier is **not** a triangular superset. It already beats the [16-address triangular corridor](https://github.com/eliottcassidy2000/math/blob/011a7c748cfba22b8b9e7de130bc0933b7778299/research/weil-gilbreath-triangular-reflection-admissible-return-corridors.md) in both size and rate. Neither result proves anything about prime consecutiveness without an extra prime-realization theorem.

## Nine addresses, exact return series

One orientation of the span-16 winner is

    0,1,3,6,10,12,13,15,16.

It has 22 recurrent states and 26 edges. Root at (0,0), and count one power of t per four signs. The root's short primitive weighs t. The other primitive travels from the root to (13,15) in six steps, on to (15,13) in four, and back to the root in six. The middle leg has a four-step loop that may repeat. Before taking the final leg, an eight-step excursion from (15,13) back to itself can repeat, with independent four-step loops at both ends of that excursion. Thus the far primitive weighs t^4(1−t)/(1−2t), exactly as in the reflected triangular construction but with a shorter connecting lane and no second near shelf. The full return series is

    (1−2t) / [(1−t)(1−2t−t^4)].

Equivalently one can certify this series by Cayley–Hamilton and the integer replay below. Its positive pole gives the stated rate. The signed-debt potential on the 22-state graph is single valued, including the parity of the step. With a sufficiently positive baseline (a multiple of an odd wheel Q), alternating change magnitudes 1 and 1+Q therefore give positive gaps and constant next row Q on every return. Modulo Q the point offsets are twice the same admissible carrier, up to a common shift.

## Exhaustiveness and exact separation

At a prime p keep an existing board if it already omits a residue; otherwise branch over removal of each full residue class. Any admissible set remains contained in one of the surviving boards: if a superset fills the residue classes, choose the class not used by that set. In [0,49], primes above 50 are irrelevant. The board counts through 3,5,7,11,13,17,19 are 3,15,105,1055,6635,15078,15608, then stabilize. Each board is itself admissible. A smaller admissible carrier can only remove edges or states, which cannot raise spectral radius. To avoid comparing a small carrier with an enclosing component of greater span, run the enumeration independently at the four upper cutoffs 3, 15, 48 and 49. These return 1, 2, 13 and 17 component types respectively. Conversely the displayed winners are attained already at spans 1, 4, 16 and 49. Monotonicity between cutoffs therefore gives the whole frontier. A fixed start and signs determine every walk, so walk growth and sign-word growth agree. Circuits visiting the extremes necessarily include a zero-velocity plateau, so the optimum can be rooted at such a state.

To check the finite spectral comparison without floating point, iterate (I+A) on a positive integer vector. The ratios (Av)_i/v_i enclose the spectral radius by Perron–Frobenius. The span-49 runner-up is below 1.211 (its active span is 49), and all the intermediate competitors besides the 9-site winner are below 1.2015; the replay uses separate cutoffs for spans below 16, 16–48 and 49. The maximal span-49 enclosure is (1.21797768,1.21797769), while the 9-site enclosure is (1.20479172,1.20479173). A distinct subgraph of a winning component cannot tie unless it contains the full winning strongly connected graph.

## Exact JavaScript replay

```js
function boards(W){
const P=[3,5,7,11,13,17,19,23,29,31,37,41,43,47,53],full=(1n<<BigInt(W+1))-1n;let L=new Set([full]),h=[];
for(const p of P){if(p>W+1)break;const mask=Array.from({length:p},()=>0n);for(let i=0;i<=W;i++)mask[i%p]|=1n<<BigInt(i);
const R=new Set;for(const x of L){if(mask.some(m=>!(m&x)))R.add(x);else for(const m of mask)R.add(x&~m);}L=R;h.push([p,L.size]);}return [L,h];}
function graph(T){const n=T.length,I=new Map(T.map((x,i)=>[x,i])),A=Array.from({length:n*n},()=>[]);for(let i=0;i<n;i++)for(let j=0;j<n;j++)for(const s of [-1,1]){const k=I.get(2*T[j]-T[i]+s);if(k!==undefined)A[n*i+j].push([n*j+k,s]);}
let at=0,D=new Int32Array(n*n).fill(-1),low=new Int32Array(n*n),S=[],inS=new Uint8Array(n*n),out=[];
function go(v){D[v]=low[v]=at++;S.push(v);inS[v]=1;for(const [w] of A[v]){if(D[w]<0){go(w);low[v]=Math.min(low[v],low[w]);}else if(inS[w])low[v]=Math.min(low[v],D[w]);}
if(D[v]===low[v]){const W=[];let w;do{w=S.pop();inS[w]=0;W.push(w);}while(w!==v);if(W.length>1)out.push(W);}}
for(let v=0;v<n*n;v++)if(D[v]<0&&A[v].length)go(v);
return out.map(W=>{const J=new Map(W.map((v,i)=>[v,i])),V=W.map(v=>[T[Math.floor(v/n)],T[v%n]]),F=W.map(v=>A[v].filter(([w])=>J.has(w)).map(([w,s])=>[J.get(w),s]));let l=Math.min(...V.flat()),h=Math.max(...V.flat());const key=(refl)=>V.map(z=>z.map(x=>refl?h-x:x-l).join()).sort().join("|");
const [a,b]=[key(0),key(1)],K=a<=b?a:b,active=[...new Set(V.flat().map(x=>a<=b?x-l:h-x))].sort((p,q)=>p-q);return {F,V,K,active};});}
const [L,H]=boards(49);
if(H.slice(0,7).map(x=>x[1]).join()!=="3,15,105,1055,6635,15078,15608"||L.size!==15608)throw Error("boards");
const U=new Map();
for(const x of L){
 const S=[];for(let i=0;i<50;i++)if(x>>BigInt(i)&1n)S.push(i);
 for(const g of graph(S))U.set(g.K,g);
}
if(U.size!==17)throw Error("components");
const best4="0,1,3,4",best16="0,1,3,6,10,12,13,15,16",
 best49="0,1,3,4,6,10,13,15,16,18,21,25,28,30,34,39,43,45,46,48,49";
function bound(F,l,h,k=1200){
 let v=F.map(()=>1n);
 for(let j=0;j<k;j++)v=F.map((row,i)=>row.reduce((s,[w])=>s+v[w],v[i]));
 return F.every((row,i)=>{
  const a=100000000n*row.reduce((s,[w])=>s+v[w],0n);
  return l*v[i]<a&&a<h*v[i];
 });
}
let found=[];
for(const g of U.values()){
 const z=g.active.join(),w=g.active.at(-1);
 if(z==="0,1"){found.push(z);if(!g.F.every(r=>r.length===1))throw Error("two");}
 else if(z===best4){found.push(z);if(!bound(g.F,118920711n,118920712n))throw Error("4");}
 else if(z===best16){found.push(z);if(!bound(g.F,120479172n,120479173n))throw Error("16");}
 else if(z===best49){found.push(z);if(!bound(g.F,121797768n,121797769n))throw Error("49");}
 else if(!bound(g.F,0n,w<16?118900000n:w<49?120150000n:121100000n,800))throw Error("loser");
}
if(found.length!==4)throw Error("maxima");
for(const [w,nBoards,nType,winners] of [[3,3,1,["0,1"]],[15,63,2,["0,1",best4]],
                                       [48,12217,13,["0,1",best4,best16]]]){
  const [L]=boards(w),G=new Map();
  for(const x of L){
    const T=[];for(let i=0;i<=w;i++)if(x>>BigInt(i)&1n)T.push(i);
    for(const z of graph(T))G.set(z.K,z);
  }
  if(L.size!==nBoards||G.size!==nType)throw Error("cutoff census");
  for(const z of winners)if(![...G.values()].some(g=>g.active.join()===z))
    throw Error("cutoff witness");
  for(const g of G.values())if(!winners.includes(g.active.join())&&
      !bound(g.F,0n,w<16?118900000n:120150000n,800))throw Error("cutoff loser");
}

const {F,V}=graph(best16.split(",").map(Number)).find(x=>x.F.length===22);
const s=V.findIndex(([a,b])=>a===0&&b===0);
let v=F.map((_,i)=>i===s?1n:0n),C=[];
for(let j=0;j<=120;j++){
 if(j%4===0)C.push(v[s]);else if(v[s])throw Error("period");
 v=F.map(r=>r.reduce((z,[i])=>z+v[i],0n));
}
const den=[1n,-3n,2n,0n,-1n,1n];
for(let i=0;i<C.length;i++)if(den.reduce((z,d,j)=>z+d*(C[i-j]??0n),0n)!==([1n,-2n][i]??0n))throw Error("series");
// The 22-dimensional four-step matrix and the proposed order-five recurrence
// make 31 checked coefficients sufficient for the formal identity.
const Hh=new Map([[s,0]]),Pp=new Map([[s,0]]),q=[s];
for(const i of q)for(const [j,z] of F[i]){
 const h=Hh.get(i)+Pp.get(i)*z,p=1-Pp.get(i);
 if(!Hh.has(j)){Hh.set(j,h);Pp.set(j,p);q.push(j);}
 else if(Hh.get(j)!==h||Pp.get(j)!==p)throw Error("lift");
}
if(q.length!==22)throw Error("root");
```

The three transfers are the [minimal four-address handoff](https://github.com/eliottcassidy2000/math/blob/66b82b2cc98e3feba270e84fb2a29b408d6fe021/research/weil-gilbreath-minimal-branching-wheel-carrier.md), the [triangular far-shelf potential](https://github.com/eliottcassidy2000/math/blob/011a7c748cfba22b8b9e7de130bc0933b7778299/research/weil-gilbreath-triangular-reflection-admissible-return-corridors.md), and the [synchronized odd-wheel entropy comparison](https://github.com/eliottcassidy2000/math/blob/060902bce3be7614e14423ef336be6d93e41a7d0/research/gilbreath-shallow-joint-wheel-sign-entropy.md). The frontier is an exact cutoff in a bounded integer carrier model, not a claim that the modular wheel entropy or actual prime-run ceiling has been maximized.
