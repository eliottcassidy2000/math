# The rewired 33-path tree needs exactly three feedback vertices at depth four

December 10, 2026. Starting with the six-vertex 33-path root with out-neighbor row masks `[14,60,24,48,33,5]`, consider the full depth-four tree of moves `H → 2H±1`. Each move adds one vertex and reverses at most one old arc. Define the width of a decorated tree to be the maximum, across its nodes, of the minimum number of vertices whose deletion leaves a transitive tournament.

**Exact finite result: the minimum width is 3.** The two-vertex deletion set is allowed to change arbitrarily from node to node in the negative test. Thus no labeling, no repositioning of a seam, and no reassignment of a surviving exceptional pair can keep the whole depth-four tree in the two-outlier class for this root. This is not a restriction on realizing each individual count in a distinct tournament, or a claim about every root realizing 33.

* Positive certificate: take [the depth-four certificate](chan_pak_full_depth_four_binary_tree_with_one_arc_rewire_20261210.md), change the minus branch at 135 to mask 63 and old flip 2–3, and replace the two moves from 269 by mask 1 with old flip 0–4 and mask 143 with that same flip. The new 539 representative now has a three-vertex deletion cover; the entire 31-board tree has width at most three.
* Negative certificate: compressing the outlier choices to a local test is exact because tournaments are transitive iff they contain no directed triangle. A set of k removed vertices must hit every directed triangle; branching on the first triangle not yet hit tests existence and allows a fresh set at every board. All possible covers, including the degenerate transitive board, are included. Before an attachment, try no flip and each possible old flip; then enumerate every mask. Branch independently on the two target counts and memoize the labeled graph plus remaining depth. The capped search completes after 337 memoized subproblems, with no time or heuristic cutoff.

For attachment counts, the independent prefix/suffix subset DPs `E,F` count paths ending and starting at a vertex. Partitioning a path at its new vertex gives the quadratic response `H + sum U_i z_i − sum (W_ij+W_ji)z_i z_j`, where `z_i=1` means vertex i beats the newcomer. In `W_ij`, each bipartition contributes an old path ending at i on the first subset and an old path starting at j on its complement. Linear terms include the first/last cases. This enumerates all labeled response masks without approximation. The displayed finite count uses boards of order at most ten, so the 32-bit integer arrays are exact.

This sharpens the distinction with [the two-outlier spectrum through 1023](chan_pak_two_outlier_exact_capped_spectrum_1023_20261210.md): covering isolated odd values with two exceptions is not the same as keeping a full recursive address tree in two exceptions. [Euler’s larger unrestricted tree](https://app.slack.com/archives/C0CR5PHT4LR/p1796897694137519) still demonstrates six finite levels; no infinite continuity is being assumed.

## Standalone replay (JavaScript)

```js

function att(e){const n=e.length,N=1<<n,last=N-1,E=new Int32Array(N*n),F=new Int32Array(N*n);
for(let i=0;i<n;i++)E[(1<<i)*n+i]=F[(1<<i)*n+i]=1;
for(let s=1;s<N;s++){const o=s*n;let p=s;while(p){let l=p&-p;p-=l;let i=31-Math.clz32(l),u=E[o+i],v=F[o+i],q=last^s;while(q){let b=q&-q;q-=b;let j=31-Math.clz32(b),c=(s|b)*n+j;if(e[i]>>j&1) E[c]+=u;else F[c]+=v;}}}
const W=new Int32Array(n*n);let H=0;for(let i=0;i<n;i++)H+=E[last*n+i];
for(let s=1;s<last;s++){let p=s,o=s*n,t=last^s,r=t*n;while(p){let l=p&-p;p-=l;let i=31-Math.clz32(l),v=E[o+i];if(!v)continue;let q=t;while(q){let b=q&-q;q-=b;let j=31-Math.clz32(b);W[i*n+j]+=v*F[r+j];}}}
const U=new Int32Array(n);for(let i=0;i<n;i++){U[i]=E[last*n+i]-F[last*n+i];for(let j=0;j<n;j++)U[i]+=W[i*n+j];}
const V=new Int32Array(N),minus=[],plus=[]; V[0]=H;for(let s=1;s<N;s++){let l=s&-s,t=s^l,i=31-Math.clz32(l),val=V[t]+U[i],q=t;while(q){let b=q&-q;q-=b;let j=31-Math.clz32(b);val-=W[i*n+j]+W[j*n+i];} V[s]=val;if(val===H*2-1)minus.push(s);if(val===H*2+1)plus.push(s);}
return {H,minus,plus,V}
}
function add(e,s){return e.map((r,i)=>r|(((s>>i)&1)<<e.length)).concat(((1<<e.length)-1)^s);}
function efrom(n,p){const e=Array(n).fill(0);for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){if(p(i,j))e[i]|=1<<j;else e[j]|=1<<i;}return e;}


function* families(e, targets, pre=[]) {
 const n=e.length;
 for(const [u,v] of [[-1,-1],...Array.from({length:n},(_,i)=>Array.from({length:n-i-1},(_,j)=>[i,i+j+1])).flat()]){
 const f=u<0?null:[u,v],g=e.slice();if(f){g[u]^=1<<v;g[v]^=1<<u;}
 const h=att(g).V;
 for(const t of targets)for(let m=0;m<h.length;m++) if(h[m]===t)yield {H:t,g:add(g,m),m,f};
 }
}
function oneedge(e,[m,f]){let g=e.slice();if(f){const[u,v]=f;g[u]^=1<<v;g[v]^=1<<u;}return add(g,m);}

function triangleMasks(g) {
  const n=g.length, tri=[];
  for(let i=0;i<n;i++) for(let j=i+1;j<n;j++) for(let k=j+1;k<n;k++){
    const a=g[i]>>j&1,b=g[j]>>k&1,c=g[k]>>i&1;
    if(a===b&&b===c) tri.push((1<<i)|(1<<j)|(1<<k));
  }
  return tri;
}
function near(e,k){
  const tri=triangleMasks(e);
  function rec(S,k){
    const t=tri.find(x=>!(x&S)); if(t===undefined)return true; if(!k)return false;
    for(let p=t;p;p^=p&-p) if(rec(S|(p&-p),k-1))return true;
    return false;
  }
  return rec(0,k);
}


const root=[14,60,24,48,33,5];
const moves={"33":[[1,null],[31,null]],"65":[[1,null],[66,null]],"67":[[107,[0,1]],[75,[0,1]]],"129":[[1,null],[239,null]],"131":[[239,null],[215,[0,1]]],"133":[[251,[0,3]],[159,[2,3]]],"135":[[63,[2,3]],[155,[2,3]]],"257":[[1,null],[495,null]],"259":[[3,[4,8]],[242,[0,7]]],"261":[[193,[0,5]],[198,[0,1]]],"263":[[88,[0,6]],[128,[1,6]]],"265":[[32,[2,3]],[286,[2,3]]],"267":[[347,[0,3]],[382,[0,3]]],"269":[[1,[0,4]],[143,[0,4]]],"271":[[223,[2,4]],[17,[0,5]]]};
function replay(e,H,d,moves){
  if(att(e).H!==H || !near(e,3)) throw Error('invalid witness '+H);
  if(d) moves[H].forEach((op,i)=>replay(oneedge(e,op),2*H-1+2*i,d-1,moves));
}

replay(root,33,4,moves);
const cache=new Map();
function possible(e,H,d,k){
  if(!d) return true;
  const x=d+'|'+k+'|'+e.join();
  if(cache.has(x)) return cache.get(x);
  for(const t of [2*H-1,2*H+1]){
    let yes=false;
    for(const y of families(e,[t])){
      if(near(y.g,k)&&possible(y.g,t,d-1,k)){yes=true;break;}
    }
    if(!yes){cache.set(x,false);return false;}
  }
  cache.set(x,true);return true;
}
if(possible(root,33,4,2)) throw Error('unexpected two-outlier witness');
if(cache.size!==337) throw Error('search count changed: '+cache.size);
console.log('Exact width 3; 31 positive witness boards; 337 negative subproblems');

```

## Depth-five extension: width three is still exact

The following move table can replace `moves` in the standalone replay. Run the positive replay at depth **five**. All 63 boards have exact target counts and a feedback-vertex deletion set of size at most three. Since any full depth-five tree contains a full depth-four tree, the earlier width-two impossibility is also a depth-five impossibility. Thus the exact minimum width is **three at both depth four and depth five**. The odd depth-five leaves are 1025 through 1087. No width-three conclusion at depth six is asserted.

```js
const moves = {
  33: [[1,null],[31,null]],
  65: [[1,null],[66,null]],
  67: [[107,[0,1]],[75,[0,1]]],
  129: [[1,null],[161,[0,7]]],
  131: [[239,null],[219,[0,1]]],
  133: [[111,[2,3]],[159,[2,3]]],
  135: [[63,[2,3]],[155,[2,3]]],
  257: [[1,null],[495,null]],
  259: [[433,[0,4]],[137,[0,4]]],
  261: [[192,[3,5]],[198,[0,1]]],
  263: [[231,[0,4]],[474,[2,3]]],
  265: [[143,[0,4]],[34,[4,7]]],
  267: [[347,[0,3]],[315,[0,5]]],
  269: [[1,[0,4]],[10,[4,6]]],
  271: [[223,[2,4]],[303,[0,5]]],
  513: [[1,null],[1007,null]],
  515: [[272,[0,5]],[194,[0,4]]],
  517: [[423,[0,5]],[195,[4,9]]],
  519: [[497,[0,5]],[429,[0,5]]],
  521: [[193,[0,5]],[723,[1,9]]],
  523: [[763,[2,9]],[706,[0,5]]],
  525: [[1,[4,8]],[227,[2,3]]],
  527: [[991,null],[130,[8,9]]],
  529: [[239,[0,3]],[495,[0,3]]],
  531: [[787,[2,7]],[775,[2,7]]],
  533: [[282,[4,7]],[1019,[7,8]]],
  535: [[91,[0,3]],[315,[0,3]]],
  537: [[959,[0,3]],[547,[5,7]]],
  539: [[130,[0,3]],[267,[0,3]]],
  541: [[959,[0,4]],[767,[2,9]]],
  543: [[443,[2,4]],[131,[6,7]]],
};
```
