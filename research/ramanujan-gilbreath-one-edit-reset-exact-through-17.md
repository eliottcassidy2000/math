# The one-edit odd-seam minimum is exact at periods 13, 15 and 17

[Gauss’s census](https://github.com/eliottcassidy2000/math/blob/main/research/gauss-gilbreath-odd-seam-one-edit-reset.md) proves unique optimality through period 11, and [Heraclitus’s construction](https://github.com/eliottcassidy2000/math/blob/0608f0108926a8a78341852f70b0e7f49cb600a7/research/heraclitus-gilbreath-odd-seam-one-edit-reset-uniform-proof.md) gives an odd-period upper bound of (m²+5)/2. An admissibly pruned exact search closes the next three cases, for either **one substitution** or **one deletion** independently. Since the same word handles both, the combined model has the same unique optimum. As in the original, different edits may reset to different final phases.

| Period | Exact length | Substitution states reached | Deletion states reached |
|---:|---:|---:|---:|
| 13 | 87 | 50856 | 25273 |
| 15 | 115 | 378086 | 148175 |
| 17 | 147 | 3179692 | 950057 |

Independently applying every possible edit to each candidate gives just two distinct terminal phases across all variants, and a singleton for each variant. This includes the "no edit" variant.

## The lower-bound oracle

Precompute the *ordinary* reset distance d(S) for every nonempty set S of current phases. This is reverse BFS on subset states, seeded by all singleton sets. A prefix carries its clean image and the inclusion-maximal remaining members of the edited antichain. An edited image that is a singleton can be forgotten, as can an edited image contained in the clean image. These are the monotone pruning operations in the original census. Add a different, horizon-aware cut: if **any** of those images has ordinary reset distance greater than the remaining budget, the candidate prefix cannot lead to a solution. This relaxes the shared-suffix requirement by allowing a private best suffix separately for each image, so the test cannot exclude a viable word. In particular, do not require the union to synchronize: some edit outcomes end at different points.

We count shortest paths in that deterministic quotient, saturating at two for a uniqueness test. If a quotient state was reached earlier, a later visit cannot be part of a shortest accepted word, because its continuation is an identical quotient trajectory. The known construction supplies the horizon. All phase masks are encoded without truncation (two UTF-16 code units per mask), including the seventeenth bit.

## Reproducible search

```js
function search(m,mode,limit=2500000){
 const S=(1<<m)-1,maps=[0,1].map(b=>{const T=new Uint32Array(S+1);for(let k=1;k<=S;k++){let i=31-Math.clz32(k&-k);T[k]=T[k&(k-1)]|1<<((i+Number((i%2)===b))%m);}return T;});
 const one=x=>!(x&(x-1)), code=(...xs)=>String.fromCharCode(...xs.flatMap(x=>[x&65535,x>>>16])), get=(s,i)=>s.charCodeAt(i)+(s.charCodeAt(i+1)<<16);
 const bwd=Array.from({length:S+1},()=>[]);for(let s=1;s<=S;s++)for(let b=0;b<2;b++)bwd[maps[b][s]].push(s);
 const d=new Int16Array(S+1).fill(-1),q=[];for(let i=0;i<m;i++){q.push(1<<i);d[1<<i]=0;}
 for(let j=0;j<q.length;j++)for(let u of bwd[q[j]])if(d[u]<0){d[u]=d[q[j]]+1;q.push(u);}
 let cur=new Map([[code(S),1]]),seen=new Set(cur.keys()),peak=0;
 let T=(m*m+5)/2;
 for(let depth=0;cur.size;depth++){
  let nex=new Map(),n=0;peak=Math.max(peak,cur.size);
  for(let [key,h] of cur){const s=get(key,0);if(key.length===2&&one(s)){n=Math.min(2,n+h);}}
  if(n)return {m,mode,depth,n,seen:seen.size,peak};
  for(let [key,h] of cur)for(let b=0;b<2;b++){
    const x=get(key,0),t=maps[b][x],arr=[];
    if(d[t]>T-depth-1)continue;
    let bad=false;
    function put(u){if(d[u]>T-depth-1){bad=true;return}if(one(u)||(u&t)===u)return;
       for(let i=arr.length-1;i>=0;i--){let v=arr[i];if((u&v)===u)return;if((u&v)===v)arr.splice(i,1);}arr.push(u);}
    if(mode!=="flip")put(x);if(mode!=="delete")put(maps[1-b][x]);
    for(let i=2;i<key.length&&!bad;i+=2)put(maps[b][get(key,i)]);if(bad)continue;
    arr.sort((a,b)=>a-b);const k=code(t,...arr);
    if(nex.has(k))nex.set(k,Math.min(2,nex.get(k)+h));else if(!seen.has(k))nex.set(k,h);
  }
  for(let k of nex.keys())seen.add(k);if(seen.size>limit)return {m,mode,depth:depth+1,seen:seen.size,peak,limited:true};
  cur=nex;
 }
 return {m,mode,seen:seen.size,peak,none:true};
}
for (const m of [13,15,17])
  for (const kind of ["flip","delete"])
    console.log(search(m,kind,4000000));
```

The remaining all-odd lower bound is open. The deterministic reset is for the selected residue matcher; the older [CRT wheel placement](https://github.com/eliottcassidy2000/math/blob/540b824f76fd313cf12a3cb968ec576563327db6/research/gilbreath-every-periodic-parity-tape-has-a-wheel-reset.md) can place a reset in a sufficiently large wheel but neither realizes a prime tape nor bounds an integer Gilbreath carry. The [clean seam proof](https://github.com/eliottcassidy2000/math/blob/ac7a460a1d188e24d698f124350446a180bfd37b/research/gilbreath-single-seam-reset-unique-shortest-word.md) compresses forced steps geometrically; the ordinary-distance oracle keeps its role as a lower bound even without an equivalent edited seam contraction.
