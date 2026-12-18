# Width-eight fixed cap 29 and exact Gilbreath lookahead staircases

Starting with a width-k strip of heights 0–3, read the rightmost value at times 0 through 2k−2. A positive probe enters from the left; require odd/even/odd/… parity. Distinguish every exact two-boundary class.

At width eight the exact **fixed-drive cap is 29**. The word **(29,8,17,10,29,16,7)** distinguishes all 25,238 boundary classes in fourteen updates on the original 65,536 strips. At cap 28 the exact search rejects every drive (it tests 50,624 partial transitions with sound pruning). This is the width-eight continuation of the [sharp width-seven fixed cap 25](https://github.com/eliottcassidy2000/math/blob/dc1daf0ff9db6097458023543c03ab6ac0ed7e70/research/gilbreath-mixed-sign-probe-width-seven-exact-cap-25.md).

Now give the observer ℓ extra old-right-edge outputs before each decision: at probe j counted from zero, reveal R_0 through R_(min(j+ℓ,k−1)). It learns them in order and never sees touched outputs early. The optimal caps are:

| Width | No lookahead | ℓ=1 | ℓ=2 | ℓ=3 | ℓ=4 | ℓ=5 | ℓ=6 | ℓ=7 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 7 | 19 | 19 | 17 | 17 | 17 | 16 | 16 | 16 |
| 8 | 24 | 24 | 24 | 24 | 22 | 22 | 22 | 22 |

The endpoints agree with the [causal and upfront-right-boundary results](https://github.com/eliottcassidy2000/math/blob/8e2dc463278778c2297e7622761e8d4975d086ff/research/gilbreath-causal-boundary-probe-width-six-eight.md). At width seven, two extra outputs buy the first two units, but **five** are necessary to match full advance access. At width eight, the first **three** extra outputs buy nothing and the fourth buys the full improvement. Neither effect follows merely from the number of already-visible boundary classes.

## Exact search and validation

The probe at time j reaches the right edge at time k+j. Since the last useful probe is j=k−2, none of the touched outputs can help select another useful probe within this deadline. The specified prefix of the old right edge therefore contains all permissible feedback.

Rotate the touched triangle. Begin with the old left edge; each probe sweeps it left to right by replacing the next entry a and running value z with |z−a|. The last z is the future right-edge output for that probe. During search, group states by complete old right edge and their already determined touched-output prefix. These groups are only bookkeeping, not available feedback. Once a group is a singleton it imposes no further constraint; once two states in a group have identical rotated diagonals, no future continuation can separate them. For each possible input the solver updates the groups and branches only by the newly revealed old-right-edge entry. All other cases are searched; at the last probe any remaining pair is a failure. Thus a rejected cap really rules out all policies in the model. Monotonicity in ℓ fills the plateaus between the checks below. A separate replay runs direct time-evolution on every original strip rather than using the rotated recurrence.

The delayed-information distinction mirrors [streaming tournament layers](https://github.com/eliottcassidy2000/math/blob/6ce661e8549987a235a4466d3f6e7dea62e1f72f/04-computation/streaming_tournament_format.py): keeping the same final record does not make the record available at the same time. This is a synthetic observer result, not a bound on real consecutive prime gaps or a proof of Gilbreath.

```js


function solve(k,H,C,mode,par=1,look=0) {
 let roots=new Map(), sig=new Set(), full=new Map(), seqs=[];
 let nd=0, runs=0;
 for(let i=0;i<(H+1)**k;i++){let v=i,A=Array.from({length:k},()=>{let d=v%(H+1);v=(v-d)/(H+1);return d}),L=[],R=[];
  while(A.length){L.push(A[0]);R.push(A.at(-1));A=A.slice(1).map((x,j)=>Math.abs(x-A[j]));}
  const sg=R.join()+"|"+L.join();if(sig.has(sg))continue;sig.add(sg);
  const key=R.join();if(!full.has(key)){full.set(key,full.size);seqs.push(R);}const r=full.get(key);
  const root=mode==="public"?r:mode==="causal"?R.slice(0,look+1).join():0;if(!roots.has(root))roots.set(root,[]);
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
    if(G.length===1)continue;const branch=mode==="causal"?(seqs[G[0].r][j+look+1]??-1):0;if(!branches.has(branch))branches.set(branches.size===0&&mode!=="causal"?0:branch,[]);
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

function replay(batch,k,H,C,mode,look=0){
 const seen=new Map(),boundary=new Set();
 for(let i=0;i<(H+1)**k;i++){
  let n=i,s=Array.from({length:k},()=>{const a=n%(H+1);n=(n-a)/(H+1);return a;});
  let a=s.slice(),L=[],R=[];while(a.length){L.push(a[0]);R.push(a.at(-1));a=a.slice(1).map((t,i)=>Math.abs(t-a[i]));}
  const truth=L.join()+"/"+R.join();boundary.add(truth);
  let node=batch.tree[mode==="public"?R.join():mode==="causal"?R.slice(0,look+1).join():0],out=[s.at(-1)];
  for(let j=0;j<2*k-2;j++){
   const y=j<k-1?(node?.y??(j%2===0?1:2)):1;
   if(j<k-1&&(y<1||y>C||y%2!==(j+1)%2))throw [j,y];
   s=[y,...s].slice(1).map((v,i)=>Math.abs(v-(i===0?y:s[i-1])));
   out.push(s.at(-1));node=node?.child?.[mode==="causal"?(R[j+look+1]??-1):0];
  }
  const key=out.join();if(seen.has(key)&&seen.get(key)!==truth)throw [i,key,truth,seen.get(key)];seen.set(key,truth);
 }
 return {strips:(H+1)**k,boundaries:boundary.size,transcripts:seen.size};
}

for(const [k,ell,cap] of [[7,0,19],[7,1,19],[7,2,17],[7,4,17],[7,5,16],[7,6,16],
                          [8,0,24],[8,3,24],[8,4,22],[8,7,22]]){
 const lo=solve(k,3,cap-1,"causal",1,ell);
 const hi=solve(k,3,cap,"causal",1,ell);
 if(lo.tree||!hi.tree)throw Error(JSON.stringify([k,ell,cap]));
 const r=replay(hi,k,3,cap,"causal",ell);
 if(r.transcripts!==(k===7?8384:25238))throw Error(JSON.stringify(r));
 console.log(k,ell,cap,r);
}
const no=solve(8,3,28,"static"), yes=solve(8,3,29,"static");
if(no.tree||!yes.tree||no.runs!==50624)throw Error("static cap");
let t=yes.tree[0],word=[];
for(let j=0;j<7;j++){word.push(t?.y??(j%2?2:1));t=t?.child?.[0];}
if(word.join()!=="29,8,17,10,29,16,7")throw Error(word.join());
const r=replay(yes,8,3,29,"static");
if(r.transcripts!==25238)throw Error(JSON.stringify(r));
```
