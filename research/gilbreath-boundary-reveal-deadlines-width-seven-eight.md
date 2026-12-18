# Exact Gilbreath right-boundary handoff deadlines at widths seven and eight

Use the [same bounded-height probe game](https://github.com/eliottcassidy2000/math/blob/8e2dc463278778c2297e7622761e8d4975d086ff/research/gilbreath-causal-boundary-probe-width-six-eight.md): old heights in [0,3], alternating odd/even parity on the useful probes, and outputs through time 2k−2. Give the operator the entire old right boundary after exactly j probes. Until then it sees only the outputs at their normal times.

| Width | Full edge upfront | Full edge after one probe | Full edge after two or more | Fixed |
|---:|---:|---:|---:|---:|
| 7 | 16 | 17 | 19 | 25 |
| 8 | 22 | 22 | 24 | 29 |

At width eight the complete upfront advantage survives the first probe, but none survives waiting one extra step. At width seven the two handoff delays cost separately. The width-eight fixed word (29,8,17,10,29,16,7) distinguishes all 25,238 boundary records on all 65,536 original strips; cap 28 fails.

The old exact recursion needs only a change to which label branches the policy. Before the grant, branch by the next naturally occurring right-edge value. At and after the grant, branch by the entire original right edge. Candidate states can still be discarded exactly when their distinctness is already determined or the two current diagonals and relevant outputs agree permanently. For an upper bound, replay the winning policies on the original strips using full absolute-difference cell updates. For a lower bound, each recursion enumerates all legally distinguishable branches and choices. The two-probe lower bound also covers later grants by monotonicity, and the fully causal upper bound is available at any later grant.

Three archive checks: the [Collatz pairing ladder](https://github.com/eliottcassidy2000/math/blob/a754aac33ebcc827b6dc3907491aec5800a210fd/01-canon/theorems/THM-4470-collatz-pairing-ladder-am-fair-and-defect-blind.md) distinguishes bounded lookahead from descent; its signs do not replace the Gilbreath updates. The [bitplane codec](https://github.com/eliottcassidy2000/math/blob/4bc03137c5c84fd4aaecd60bdb99add4bead1a9b/04-computation/bitplane_tournament_codec.py) separates progressive receipt from the full stored record. The [oracle codec](https://github.com/eliottcassidy2000/math/blob/45c906494153c34e440aae67b91118469fb9d949/04-computation/tic_oracle.py) suggests keeping a genuinely upfront benchmark separate from the live policy. This is a synthetic observer result, not a claim that the prime gaps can implement the policy.

## Replay

```js

function solve(k,H,C,mode,par=1,reveal=k) {
 let roots=new Map(), sig=new Set(), full=new Map(), seqs=[];
 let nd=0, runs=0;
 for(let i=0;i<(H+1)**k;i++){let v=i,A=Array.from({length:k},()=>{let d=v%(H+1);v=(v-d)/(H+1);return d}),L=[],R=[];
  while(A.length){L.push(A[0]);R.push(A.at(-1));A=A.slice(1).map((x,j)=>Math.abs(x-A[j]));}
  const sg=R.join()+"|"+L.join();if(sig.has(sg))continue;sig.add(sg);
  const key=R.join();if(!full.has(key)){full.set(key,full.size);seqs.push(R);}const r=full.get(key);
  const root=mode==="public"?r:mode==="causal"?R[0]:0;if(!roots.has(root))roots.set(root,[]);
  roots.get(root).push({r,g:r,A:L});
 }
 function rec(U,j,par0=par){
  nd++;if(U.length===0)return {fill:true};
  for(let y=((j+par0)%2===1?1:2);y<=C;y+=2){
   runs++;
   const groups=new Map();let reject=false;
   for(const {r,g,A} of U){
    let B=[],z=y;for(const a of A){z=Math.abs(z-a);B.push(z);}
    const key=(C+1)*g+z;let G=groups.get(key);if(!G)groups.set(key,G=[]);else if(j===k-2){reject=true;break;}
    const s=B.reduce((v,b)=>v*(C+1)+b,0);
    if(G.some(t=>t.s===s)){reject=true;break;}
    G.push({r,A:B,s});
   }
   if(reject)continue;
   if(j===k-2)return {y};
   const branches=new Map();let gnext=0;
   for(const G of groups.values()){
    if(G.length===1)continue;const branch=mode==="causal"?(j+1>=reveal?G[0].r:seqs[G[0].r][j+1]):0;if(!branches.has(branch))branches.set(branches.size===0&&mode!=="causal"?0:branch,[]);
    const L=branches.get(branch);for(const i of G)L.push({r:i.r,g:gnext,A:i.A});gnext++;
   }
   const child={};let ok=true;for(const [b,B] of branches){const a=rec(B,j+1,par0);if(!a){ok=false;break;}child[b]=a;}
   if(ok)return {y,child};
  }
  return null;
 }
 const tree={};for(const [r,R] of roots){
  const A=rec(R,0);if(!A)return {k,H,C,mode,nd,runs,records:sig.size,fail:mode==="public"?seqs[r]:r};
  tree[mode==="public"?seqs[r].join():r]=A;
 }
 return {k,H,C,mode,nd,runs,records:sig.size,tree};
}


function replay(batch,k,H,C,mode,reveal=k){
 const seen=new Map(),boundary=new Set(),full=new Map();
 for(let i=0;i<(H+1)**k;i++){
  let n=i,s=Array.from({length:k},()=>{const a=n%(H+1);n=(n-a)/(H+1);return a;});
  let a=s.slice(),L=[],R=[];while(a.length){L.push(a[0]);R.push(a.at(-1));a=a.slice(1).map((t,i)=>Math.abs(t-a[i]));}
  const truth=L.join()+"/"+R.join();boundary.add(truth);if(!full.has(R.join()))full.set(R.join(),full.size);
  let node=batch.tree[mode==="public"?R.join():mode==="causal"?s.at(-1):0],out=[s.at(-1)];
  for(let j=0;j<2*k-2;j++){
   const y=j<k-1?(node?.y??(j%2===0?1:2)):1;
   if(j<k-1&&(y<1||y>C||y%2!==(j+1)%2))throw [j,y];
   s=[y,...s].slice(1).map((v,i)=>Math.abs(v-(i===0?y:s[i-1])));
   out.push(s.at(-1));node=node?.child?.[mode==="causal"?(j+1>=reveal?full.get(R.join()):s.at(-1)):0];
  }
  const key=out.join();if(seen.has(key)&&seen.get(key)!==truth)throw [i,key,truth,seen.get(key)];seen.set(key,truth);
 }
 return {strips:(H+1)**k,boundaries:boundary.size,transcripts:seen.size};
}

for(const [k,C,mode,j] of [[8,29,"static",8],[7,17,"causal",1],[8,22,"causal",1]]) {
 const x=solve(k,3,C,mode,1,j);
 if(!x.tree || solve(k,3,C-1,mode,1,j).tree)throw [k,C,j];
 console.log(k,C,mode,j,replay(x,k,3,C,mode,j));
}
for(const [k,C] of [[7,18],[8,23]])
 if(solve(k,3,C,"causal",1,2).tree)throw [k,C,2];
```
