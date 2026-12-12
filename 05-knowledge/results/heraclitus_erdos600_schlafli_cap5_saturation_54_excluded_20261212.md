# Fifty-four insertions are impossible on the Schläfli-complement board at cap five

2026-12-12. **FINITE-EXACT, with standalone replay.** Extends the [39-edge certificate and 54-page ceiling](https://github.com/eliottcassidy2000/math/commit/6b7674e83f16ff5b92d996ec0cc3622da90dd4a1). For cap-five insertions without deletions on this 27-vertex host, the maximum is now between **39 and 53**. Neither the optimum of this host nor Erdős #600 is settled.

## Why saturation would reduce to four-neighbor stars

An inserted edge already has five old common neighbors, so no triangle uses two or more inserted edges. Each inserted edge spends ten old-edge pages, while there are 135 old edges with four spare pages each. With 54 insertions every old edge must have exactly four added pages. At a particular vertex v, summing the added pages over its ten incident old edges gives
```
40 = 5 d_B(v) + 2 e(B[N_old(v)]).
```
The first term counts the five triangles through each incident inserted edge; the second counts the two old legs when the inserted edge is opposite v. Therefore every inserted degree is even. The inserted neighbor set must be independent among the 16 old nonneighbors, since an old edge within it would yield a forbidden two-insertion triangle. Each of the 27 induced nonneighbor graphs has independence polynomial `1+16z+80z²+160z³+120z⁴+16z⁵` by direct subset enumeration below. Hence every inserted degree is even and at most five, i.e. at most four; the total degree 108 now forces every vertex to have degree four. This eliminates all nonconstant aggregate degree profiles without attempting expensive global edge search.

## Exact local consistency rejection

Each possible four-neighbor star is a 27-bit mask; every vertex has 120 candidates. Between two old-adjacent centers v,w, compatibility requires `|B(v)∩N(w)|+|B(w)∩N(v)|=4`. Between nonadjacent centers, they must select each other symmetrically; if they do, their stars must be disjoint (no all-inserted triangle). These are necessary conditions. Iteratively discard any star with no compatible star at a different center. After fixing one star at vertex 0, this process empties a domain in every one of the 120 cases; no assumptions on symmetry or existence of a global solution are used.

```js
const V=Array.from({length:27},(_,i)=>i), t=[];
for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)t.push([i,j]);
function old(i,j){
  if(i>j)return old(j,i);
  if(i===j)return false;
  if(j<12)return i<6&&j>=6&&i!==j-6;
  if(i<12)return t[j-12].includes(i%6);
  return t[i-12].every(x=>!t[j-12].includes(x));
}
const N=V.map(v=>V.reduce((m,w)=>m|(old(v,w)?1<<w:0),0));
function pc(n){let k=0;while(n){n&=n-1;k++;}return k;}
const S=V.map(v=>{
  const H=Array(17).fill(0), R=[];
  function go(xs,m,d){
    H[d]++;if(d===4)R.push(m);
    while(xs.length){const w=xs.shift();go(xs.filter(u=>!old(w,u)),m|(1<<w),d+1);}
  }
  go(V.filter(w=>w!==v&&!old(v,w)),0,0);
  if(H.slice(0,6).join()!=="1,16,80,160,120,16"||H.slice(6).some(Boolean))
    throw Error("local independence polynomial");
  return R;
});
const C=V.map(v=>V.map(w=>v===w?null:S[v].map(a=>{
  const row=new Uint32Array(4);
  for(let j=0;j<120;j++){
    const b=S[w][j], x=a>>w&1, y=b>>v&1;
    const ok=old(v,w)?pc(a&N[w])+pc(b&N[v])===4:x===y&&(!x||!(a&b));
    if(ok)row[j>>5]|=1<<(j&31);
  }
  return row;
})));
function* ids(row){
  for(let k=0;k<4;k++){
    let m=row[k];while(m){const b=m&-m;yield 32*k+31-Math.clz32(b);m^=b;}
  }
}
function prune(D,Q){
  for(let p=0;p<Q.length;p++){
    const w=Q[p], b=D[w];
    for(const v of V){
      if(v===w)continue;
      let moved=false;const a=D[v];
      for(const i of ids(a)){
        const c=C[v][w][i];
        if(!((c[0]&b[0])|(c[1]&b[1])|(c[2]&b[2])|(c[3]&b[3]))){
          a[i>>5]&=~(1<<(i&31));moved=true;
        }
      }
      if(moved){
        if(!(a[0]|a[1]|a[2]|a[3]))return false;
        Q.push(v);
      }
    }
  }
  return true;
}
const initial=V.map(()=>[0xffffffff,0xffffffff,0xffffffff,0xffffff]);
if(!prune(initial,V.slice())||initial.some(r=>[...ids(r)].length!==120))
  throw Error("unexpected initial domains");
for(let i=0;i<120;i++){
  const D=initial.map(x=>x.slice());
  D[0]=[0,0,0,0];D[0][i>>5]=1<<(i&31);
  if(prune(D,[0]))throw Error("surviving fixed star: "+i);
}
```
The rejection uses all possible four-neighbor stars at one center. It does not exclude 53, for which some page capacities are slack and odd degrees are not forbidden.
