# Erdős #151: exact closed local family for the three-word transfer

This extends [Hadamard's one-step transfer census](https://github.com/eliottcassidy2000/math/commit/6ed9be62a62c828bc5e3246db1082f29d2991587). The abstract universe consists of all residual triangle-free graphs on at most eight vertices of degree at most four, frozen edge colors, and two to four independent named marked sites of reduced degree at most three. An outgoing port is an unmarked site of degree two to four. Keep the exact existential transfer in that note.

Among all 544 ordered nonempty banks of at most three words pinning a coordinate, the **greatest closed family has 522 members**: 4 at arity two, 38 at arity three, and all 480 at arity four. It contains all 86 port-permuted original banks and all 78 minimizing second-transfer masks. The graph census has 2,318,844 trapped states. Closure here means every trapping chart has SOME outgoing port whose bank is in the family (or an empty bank, an immediate escape). It is not a claim about fresh physical vertices or global termination.

For each input bank, record one disjunctive clause per trapping chart, containing every eligible output bank with at most three words and no complementary pair. Pinless banks in these clauses are harmless: they cannot lie in the candidate family. Keep all outgoing choices, not merely the smallest. Start from all 544 input states, even the six for which there is no trapping chart; those belong vacuously. Simultaneous deletion removes exactly 22 choices on the first pass, then zero. Monotonicity of the deletion eliminates every excluded state from any possible closed subfamily. This proves exact closure and gives uniform local continuation as long as the physical chart hypotheses remain valid. Several original output masks are among the six vacuous states, so deleting unobserved states would falsely report a closure failure.

Three archive routes: the [half-edge odd-cycle test](https://github.com/eliottcassidy2000/math/commit/e8e458d094e79039b5e4ba815fba58856b620a16) says to retain the allowed outgoing directions; the [fused Hall compiler](https://github.com/eliottcassidy2000/math/commit/4cffc1b2b2782dbae390e340fec8487cf5a91376) treats a joint list as an existential constraint; [finite matrix end-extension sealing](https://github.com/eliottcassidy2000/math/blob/59877062625389fa270cf498a0ed1f283cb9342a/research/shannon-poveda-ultimate-l-finite-matrix-end-extension-sealing.md) supplies the closure-vs-absorption distinction. The physical question now isolated is whether some outgoing port in the closed family can be taken fresh relative to the entire earlier collar, or an earlier contact can itself be repaired.

## Executable replay

```js


const edgeId=(n,i,j)=>i*n+j; // only graph matrices encoded adjacency bit rows
function perms(a){return a.length?a.flatMap((v,i)=>perms(a.filter((x,j)=>i!==j)).map(p=>[v,...p])):[[]]}
function canon(A){
 let n=A.length,groups=new Map(),deg=A.map(x=>x.toString(2).replaceAll("0","").length);
 for(let i=0;i<n;i++){if(!groups.has(deg[i]))groups.set(deg[i],[]);groups.get(deg[i]).push(i)}
 let P=[[]];for(let g of [...groups.keys()].sort((a,b)=>a-b)){let q=perms(groups.get(g));P=P.flatMap(p=>q.map(r=>p.concat(r)))}
 let min=Infinity,best;for(let p of P){let c=0,z=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++,z++)c|=((A[p[i]]>>p[j])&1)<<z;if(c<min){min=c;best=p}}
 return [min,best.map(i=>best.reduce((s,j,k)=>s|(((A[i]>>j)&1)<<k),0))];
}
function graphs(maxd){
 let L=[[0]],all=[[],L];
 for(let n=2;n<=8;n++){
   let M=new Map();
   for(let A of L)for(let p=0;p<1<<(n-1);p++){
    if(p.toString(2).replaceAll("0","").length>maxd)continue;
    if(A.some((r,i)=>(p>>i&1)&&((p&r)||r.toString(2).replaceAll("0","").length>=maxd)))continue;
    let B=A.map((r,i)=>r|((p>>i&1)<<(n-1)));B.push(p);let [c,C]=canon(B);if(!M.has(c))M.set(c,C)
   }
   L=[...M.values()];all.push(L)
 }
 return all;
}

function sourceRows(){
 let R=[];
 for(let A of [[2,9,9,14],[6,9,9,14],[9,9,10,14],[9,9,14,14]]){
 let E=[[4,5],[4,6]];
 for(let u=0;u<4;u++)for(let v=0;v<4;v++)if(A[u]>>v&1)E.push([u,v+4]);
 for(let c=0;c<1<<E.length;c++){
 let X=[];for(let x=0;x<256;x++)if(E.every(([u,v],i)=>!((x>>u&1)===(x>>v&1)&&(x>>u&1)===(c>>i&1))))X.push(x);
 let Q=[...new Set(X.map(x=>x&15))];
 if(Q.length!==1||Q[0].toString(2).replaceAll("0","").length!==2)continue;
 for(let h=4;h<8;h++){
 let P=E.filter(e=>e.includes(h)).map(([u,v])=>u===h?v:u),bad=0;
 for(let w=0;w<1<<P.length;w++){
 let ok=false;
 for(let x=0;x<256&&!ok;x++){
 if(x>>h&1||(x&15)===Q[0])continue;
 if(E.some(([u,v],i)=>u!==h&&v!==h&&(x>>u&1)===(x>>v&1)&&(x>>u&1)===(c>>i&1)))continue;
 for(let k=0;k<2;k++)if(P.every((v,j)=>(x>>v&1)!==k||(w>>j&1)!==k))ok=true;
 }
 if(!ok)bad|=1<<w;
 }
 let g=0,b=0;for(let i=0;i<P.length;i++)for(let j=i+1;j<P.length;j++,b++)if(E.some(([u,v])=>(u===P[i]&&v===P[j])||(v===P[i]&&u===P[j])))g|=1<<b;
 R.push({A,h,P,bad,g,k:P.length})
 }
 }
 }
 return R;
}

function perms(a){return a.length?a.flatMap((v,i)=>perms(a.filter((x,j)=>i!==j)).map(p=>[v,...p])):[[]]}
function pop(x){let s=0;while(x){x&=x-1;s++}return s}
function scan(G,R){
 let F={2:new Set(),3:new Set(),4:new Set()},look={2:new Map(),3:new Map(),4:new Map()};
 for(let r of R)for(let p of perms([...Array(r.k).keys()])){
 let m=0;for(let w=0;w<1<<r.k;w++)if(r.bad>>w&1)m|=1<<p.reduce((s,v,i)=>s|((w>>v&1)<<i),0);F[r.k].add(m)
 }
 for(let k=2;k<=4;k++)for(let f of F[k])for(let s=f;s;s=(s-1)&f){let a=look[k].get(s)??[];a.push(f);look[k].set(s,a);}
 let clauses=new Map(); let num=0,hist={},types={},examples={},banks=new Set(),orig=new Map();
 for(let n=2;n<=8;n++)for(let A of G[n]){
 let E=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(A[i]>>j&1)E.push([i,j]);
 let X=Array.from({length:1<<E.length},()=>[]);
 for(let x=0;x<1<<n;x++){let base=0,free=0;for(let i=0;i<E.length;i++){let [u,v]=E[i];if((x>>u&1)===(x>>v&1))base|=((x>>u&1)^1)<<i;else free|=1<<i}
 for(let a=free;;a=(a-1)&free){X[base|a].push(x);if(!a)break}}
 let P=[];
 for(let s=1;s<1<<n;s++){let k=pop(s);if(k<2||k>4||A.some((r,i)=>(s>>i&1)&&((r&s)||pop(r)>=4)))continue;let p=[...Array(n).keys()].filter(i=>s>>i&1),words=Array.from({length:1<<n},(_,x)=>p.reduce((z,j,i)=>z|((x>>j&1)<<i),0));P.push({p,k,words,s})}
 let W=A.map((a,w)=>[...Array(n).keys()].filter(j=>a>>j&1));
 // for each w, map x and h-w color to allowed w's input mask (w-deleted x).
 let allow=W.map((q,w)=>Array.from({length:1<<n},(_,x)=>{
 let m=0;for(let v=0;v<1<<q.length;v++)if(q.every((j,k)=>(x>>j&1)!==(x>>w&1)||(v>>k&1)!==(x>>w&1)))m|=1<<v;return m
 }));
 for(let c=0;c<X.length;c++){let S=X[c];if(!S.length)continue;
 let and=(1<<n)-1,or=0;for(let x of S){and&=x;or|=x}let pinned=and|(((1<<n)-1)^or);if(!pinned)continue;
 let validWithout=new Map();
 for(let {p,k,words,s} of P){if(!p.some(i=>pinned>>i&1))continue;let B=0;for(let x of S)B|=1<<words[x];let fits=look[k].get(B);if(!fits)continue;
 let Q=[];
 for(let w=0;w<n;w++)if(!(s>>w&1)&&W[w].length>=2){
 let L=validWithout.get(w);if(!L){L=[];for(let x=0;x<1<<n;x++)if(E.every(([u,v],i)=>u===w||v===w||!((x>>u&1)===(x>>v&1)&&(x>>u&1)===(c>>i&1))))L.push(x);validWithout.set(w,L)}
 let U=new Uint32Array(1<<k);for(let x of L)U[words[x]]|=allow[w][x];Q.push({w,U})
 }
 for(let f of fits){num++;let m=99,best=[];for(let {w,U} of Q){let good=0;for(let q=0;q<1<<k;q++)if(!(f>>q&1))good|=U[q];let bad=((1<<(1<<W[w].length))-1)^good,nb=pop(bad);let comp=false;for(let a=0;a<1<<W[w].length;a++)if((bad>>a&1)&&(bad>>(((1<<W[w].length)-1)^a)&1))comp=true;if(comp)continue;if(nb<=3){let id=k+','+f;let list=clauses.get(id);if(!list){list=new Set();clauses.set(id,list)}; (list.tmp??=[]).push(W[w].length+','+bad)}if(nb<m){m=nb;best=[]}if(nb===m)best.push({w,bad,d:W[w].length})}
 {let id=k+','+f;let L=clauses.get(id)??new Set();L.add([...new Set(L.tmp??[])].sort().join(';'));L.tmp=[];clauses.set(id,L)} hist[m]=(hist[m]||0)+1;
 let key=[k,pop(f),m].join(',');types[key]=(types[key]||0)+1;if(!examples[m])examples[m]={A,E,c,p,f,B,best,S};
 for(let b of best)banks.add([b.d,b.bad].join(','));
 }
 }
 }
 }
 return {num,hist,banks:[...banks],clauses:[...clauses].map(([k,v])=>[k,[...v]])}
}


const G=graphs(4), R=sourceRows(), first=scan(G,R);
let F=[];
for(let k=2;k<=4;k++){
 let w=1<<k;
 for(let f=1;f<1<<w;f++){
  if(pop(f)>3)continue;
  let a=w-1,b=0;
  for(let x=0;x<w;x++)if(f>>x&1){a&=x;b|=x}
  if(a||b!==w-1)F.push({k,bad:f});
 }
}
let out=scan(G,F), cs=new Map(out.clauses), S=new Set(F.map(({k,bad})=>[k,bad].join(',')));
let rounds=[];
for(;;){
 let removed=[...S].filter(id=>cs.get(id)?.some(l=>!l.split(';').some(w=>S.has(w)||w.endsWith(',0'))));
 rounds.push(removed.length);if(!removed.length)break;for(let id of removed)S.delete(id);
}
let inputs=new Set();
for(let r of R)for(let p of perms([...Array(r.k).keys()])){
 let m=0;for(let w=0;w<1<<r.k;w++)if(r.bad>>w&1)m|=1<<p.reduce((s,v,i)=>s|((w>>v&1)<<i),0);
 inputs.add([r.k,m].join(','));
}
let byDegree=[2,3,4].map(k=>[...S].filter(s=>s.startsWith(k+',')).length);
if(F.length!==544||out.num!==2318844||JSON.stringify(rounds)!=='[22,0]'||S.size!==522||
 JSON.stringify(byDegree)!=='[4,38,480]'||inputs.size!==86||[...inputs,...first.banks].some(x=>!S.has(x)))throw Error("closure replay");
console.log({rounds,byDegree,n:S.size,inputs:inputs.size,firstOutputBanks:first.banks.length});

```

## Compression sharpened: two words do not suffice, even with an initial warm-up

Apply [Kaczynski's double-perpendicular test](https://github.com/eliottcassidy2000/math/commit/c60ca7c454514b4624403d3ec51eff6d6266b02f) to the same 2,318,844 chart clauses. There are 22, 64, and 106 intrinsically closed pinned banks at caps 1, 2, 3. Fixed-point pruning gives respectively 12, 28, and 106. At cap two, the simultaneous survivor counts are 64,56,32,28. All 28 surviving banks are four-port and form four orbits under port permutations and global bit complement: least numeric mask representatives 2,8,10,40 with orbit sizes 8,6,6,8. At three every intrinsic bank remains.

Allow any number of warm-up steps using up to three words, but ask for a uniform guarantee of entering the 28-state two-word closed family. Start the usual reachability attractor from those 28, and add a bank iff every possible trapping chart from it has a choice landing in the current attractor, or an immediate empty escape. The first expansion adds zero. Therefore the other 78 cannot be forced into that lower-budget regime in this abstract chart game, even with arbitrarily many allowed warm-up rounds (the environment chooses a retaining chart each step). Of the previous scan's 78 labeled minimizing outputs, 54 lie in that 78-state complement. This is not a claim that repeat choices can be glued into a physical graph.

Replay addition, immediately after the earlier code:
```js
function perp(k,s){
 let z=0;
 for(let a=0;a<1<<k;a++){
  let ok=true;
  for(let b=0;b<1<<k;b++)if(s>>b&1){let t=a&b;if(t===a||t===b){ok=false;break}}
  if(ok)z|=1<<a;
 }
 return z;
}
function fixed(cap){
 let Q=new Set(F.filter(({k,bad})=>pop(bad)<=cap&&perp(k,perp(k,bad))===bad).map(({k,bad})=>[k,bad].join(',')));
 let log=[Q.size];
 for(;;){
  let d=[...Q].filter(k=>cs.get(k)?.some(l=>!l.split(';').some(w=>Q.has(w)||w.endsWith(',0'))));
  if(!d.length)break;
  for(let k of d)Q.delete(k);log.push(Q.size);
 }
 return {Q,log};
}
let one=fixed(1),two=fixed(2),three=fixed(3);
let grow=[...three.Q].filter(k=>!two.Q.has(k)&&(!cs.has(k)||cs.get(k).every(l=>l.split(';').some(w=>two.Q.has(w)||w.endsWith(',0')))));
if(JSON.stringify([one.log,two.log,three.log])!=='[[22,14,12],[64,56,32,28],[106]]'||grow.length||first.banks.filter(x=>!two.Q.has(x)).length!==54)throw Error('sharp cap replay');
```

This is an instance of [first-hit complementary witness trees](https://github.com/eliottcassidy2000/math/commit/f3ca2be08cbfce42724a706de2069e71c3e8e1ba), [named half-edge returns](https://github.com/eliottcassidy2000/math/commit/e8e458d094e79039b5e4ba815fba58856b620a16), and [the fixed-path staircase order](https://github.com/eliottcassidy2000/math/commit/c81ebafa90713acb2c8c7dca53184c89490f6f94): respectively the first entry target, retention of its actual receiver, and distinction between shrinking a local mask and realizing a return.

### Correction: physical port order requires whole orbits

The preceding 12 and 28 survivor counts are for the canonical labelled scan, where independently pruned banks need not include their complete port-permutation orbits. They are **not physically order-independent closed families**. [Kaczynski’s order-complete audit](https://github.com/eliottcassidy2000/math/commit/0ede01e89aefd7cc68359235b29ebc2cd29b077e) removes whole failed orbits and gives zero nonempty survivors at either lower cap. The 106-member three-word family is unchanged. In fact the original 86 banks alone suffice at cap three.

One can also ask whether a resolver using those 86 banks can force an eventual 2- or 4-port state (which would then have at least two outgoing choices in Kaczynski's directional census). Start the reachability attractor with all 68 such banks. The first expansion adds none: each of the other 18 has a trapping chart whose admissible original-family successors all have arity three. This statement uses the whole 68-state target, which is port-permutation invariant. It is a local game statement; obtaining physically fresh centers along that adversarial three-port run is not asserted. Replay using the existing variables follows.
```js
let targets=new Set([...inputs].filter(k=>!k.startsWith('3,')));
let add=[...inputs].filter(k=>!targets.has(k)&&(!cs.has(k)||cs.get(k).every(l=>l.split(';').some(w=>targets.has(w)||w.endsWith(',0')))));
if(targets.size!==68||add.length)throw Error('arity escape replay');
```
