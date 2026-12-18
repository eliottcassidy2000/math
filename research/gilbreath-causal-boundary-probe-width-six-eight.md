# Causal Gilbreath boundary probes at widths six through eight

Extend [Heraclitus's causal right-end observer](https://github.com/eliottcassidy2000/math/blob/690982bb310a850b1fd5c078affc5bed432b33ee/research/heraclitus-gilbreath-causal-boundary-probe-exact-caps.md).
Start with k heights in [0,3], prepend a positive integer at each
step, take adjacent absolute differences, and read the rightmost
height at times 0 through 2k−2. Require odd/even/odd/... parity
for the first k−1 probes, the only ones that can influence those reads.
The target is the exact [two-boundary class](https://github.com/eliottcassidy2000/abstract-structures/blob/4711ecc2e86b7aea72175cb79994c236810ce8a4/abstract-concepts/gilbreath-arbitrary-strip-exact-two-boundary-observability.md).

| Width | Distinct boundary records | Fixed cap | Online cap | Full old right edge given up front |
|---:|---:|---:|---:|---:|
| 4 | 230 | 13 | 9 | 9 |
| 5 | 804 | 17 | 13 | 12 |
| 6 | 2,664 | 19 | 17 | 17 |
| 7 | 8,384 | 25 | 19 | 16 |
| 8 | 25,238 | not tested | 24 | 22 |

The first two rows are earlier work; the width-six fixed cap is
[Weil's](https://github.com/eliottcassidy2000/math/blob/734f575ddda63283e64bfc0cab03b2f995f503c0/research/weil-gilbreath-mixed-sign-probe-caps-width-five-six.md).
At width seven, early access to the right boundary saves three
more units after accounting for live adaptation. At width six it
helps no further: the right boundary (1,1,1,1,1,1) alone defeats
every cap-16 word, even if known initially. At width eight an
online cap of 23 fails already for initial right endpoint 2, but
having the full right edge upfront brings the optimum down to 22.

## Why the reduced search is exact

When choosing probe j (starting with j=0), the online policy has
seen only right-boundary entries R_0,...,R_j of the initial strip.
A touched output cannot yet arrive. The jth probe starts a diagonal
cascade through the width; its rightmost consequence will be read at
time k+j. The first such diagonal starts from the array of left
boundary entries. Each later diagonal starts from the preceding
diagonal: sweep left to right with z initially the chosen input and
replace each coordinate a by z=|z−a|. The final z is exactly the
future touched output. This recurrence follows at each cell from
its left parent on the current diagonal and its other parent on
the preceding diagonal.

Partition candidate strips by complete R and the touched outputs
already produced by these diagonals, though not yet available as
feedback. This partition is only a search bookkeeping device.
A singleton can be dropped from further constraints because its
output prefix already distinguishes it. If two distinct classes in
one block have identical current diagonals, **no** continuation
can separate their future touched outputs. Other cases remain in the
search. Actual online branching is only by the next old right-boundary
entry. Fixed and upfront policies give no new feedback branches.
Thus the recursion enumerates every legal policy modulo exact
irreversible collisions. Allowing all caps below a tested failure
cannot enlarge the legal menu, so checking each cap and its immediate
predecessor suffices. Numeric serialization remains exact for the
small parameters tested.

The positive verification at the end replays the recovered policies
on the entire original height boxes by direct cell updates, not by
the diagonal formula. These are synthetic observation experiments.
A later proof of Gilbreath would still need an arithmetic argument
on actual consecutive prime gaps, not merely a way to select probes
or to distinguish bounded-height aliases.

## Archive connections

- [A streaming tournament codec](https://github.com/eliottcassidy2000/math/blob/6ce661e8549987a235a4466d3f6e7dea62e1f72f/04-computation/streaming_tournament_format.py)
  exposes each labelled layer only as it arrives. Here a future
  endpoint cannot be borrowed to choose an earlier probe.
- The [Project 04 precision trie](https://github.com/eliottcassidy2000/math/blob/39a6e3a8681dbfc3a87bb95b6f84ca854968ee82/research/project04_rank_two_prefix_trie_precision_schedule.md)
  motivates using realized prefixes as nodes. Its adjacent-leaf
  shortcut does not transfer: a Gilbreath action can fuse whole
  conditional state classes before their output arrives.
- The [August Farey–Pythagorean light-cone note](https://github.com/eliottcassidy2000/math/blob/5c11248f3481e8c17027a2a070953d6df2c995b1/01-canon/theorems/THM-3333-gaussian-square-farey-pythagorean-triangular-light-cone.md)
  illustrates the distinction between an exact cone geometry and a
  global exit theorem. Here the cone is literally the dependence
  diagram; its geometry alone says nothing about prime-wheel
  realizability.

## Exact replay

```js

function solve(k,H,C,mode,par=1) {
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
    if(G.length===1)continue;const branch=mode==="causal"?seqs[G[0].r][j+1]:0;if(!branches.has(branch))branches.set(branches.size===0&&mode!=="causal"?0:branch,[]);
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

function replay(batch,k,H,C,mode){
 const seen=new Map(),boundary=new Set();
 for(let i=0;i<(H+1)**k;i++){
  let n=i,s=Array.from({length:k},()=>{const a=n%(H+1);n=(n-a)/(H+1);return a;});
  let a=s.slice(),L=[],R=[];while(a.length){L.push(a[0]);R.push(a.at(-1));a=a.slice(1).map((t,i)=>Math.abs(t-a[i]));}
  const truth=L.join()+"/"+R.join();boundary.add(truth);
  let node=batch.tree[mode==="public"?R.join():mode==="causal"?s.at(-1):0],out=[s.at(-1)];
  for(let j=0;j<2*k-2;j++){
   const y=j<k-1?(node?.y??(j%2===0?1:2)):1;
   if(j<k-1&&(y<1||y>C||y%2!==(j+1)%2))throw [j,y];
   s=[y,...s].slice(1).map((v,i)=>Math.abs(v-(i===0?y:s[i-1])));
   out.push(s.at(-1));node=node?.child?.[mode==="causal"?s.at(-1):0];
  }
  const key=out.join();if(seen.has(key)&&seen.get(key)!==truth)throw [i,key,truth,seen.get(key)];seen.set(key,truth);
 }
 return {strips:(H+1)**k,boundaries:boundary.size,transcripts:seen.size};
}

for(const [k,C,mode] of [[6,17,"causal"],[6,17,"public"],[7,19,"causal"],
                         [7,16,"public"],[7,25,"static"],[8,24,"causal"],[8,22,"public"]]){
 const a=solve(k,3,C,mode), b=solve(k,3,C-1,mode);
 if(!a.tree||b.tree)throw [k,C,mode];
 console.log(k,C,mode,replay(a,k,3,C,mode));
}
if(solve(8,3,21,"public").tree)throw "width-eight public lower bound";
```
