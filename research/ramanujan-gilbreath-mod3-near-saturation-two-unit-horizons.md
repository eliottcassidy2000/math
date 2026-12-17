# The mod-3 edge-drive bound: sharp one- and two-unit slack horizons

Use the [mod-3 plateau bound and equality automaton](https://github.com/eliottcassidy2000/math/blob/66c67078705099433aae78342a5fea710a00bd63/research/gilbreath-mod3-edge-drive-and-wheel-saturation-horizons.md): a positive half-gap word with cap G≥5, G=2 mod 3 and every running residue a unit has exposed-edge drive at most (G−2)r+3 for r input gaps. The loss from this bound is a sum of nonnegative integer deficits. For loss ≤2, an **exact equality prefix plus at most two appended gaps** suffices, not a triangle of width r. On the 7# and 13# residue wheels with G=5, allowing a loss of two does **not** buy even one new gap.

## Why the first loss is forced to the end

Write C=G−2. At fold 2 and later the whole row has cap C, so an exposed edge smaller than C can return to C only by going from zero against a neighbor C. The zero itself costs C≥3, excluded by total loss ≤2. Thus once a late positive deficit appears, every later step costs at least one unit. For r≥5 this already forces the fold-2 edge to equal C.

The initial two quotas are G and G−1. If their combined loss is 1 or 2, the only possible (g₀,g₁) are (G,2), (G,3), and (G−1,1): any loss at g₀ with the full G−1 first fold is impossible. The first and third cases have first-fold entry C. To reach C again at fold 2 they require the next first-fold entry to be zero, so the gap 2 or 1 repeats; both repeats violate the mod-3 guard. In the remaining case the first-fold entry is C−1, with a next neighbor at most C+1; C−1≥2, and their absolute difference cannot be C. Hence the first two quotas also saturate. The original equality theorem now covers the prefix through the last edge before the first loss. At most two input gaps remain.

## Two appended gaps are an explicit finite check

For an equality prefix of length n≥3, append gaps u,v. Let j be the first-fold absolute difference from the old last gap to u. The second row of the extended word ends in a=|j−1| and b=||v−u|−j|, after C followed by n−3 zeros. With only u appended the loss is a. For both, the first added edge is C−a, and the second is `|C−a−F_a^(n−2)(b)|`, with F_a(z)=|a−z|. Each fold of a right-hand row [zeros,a,b] removes one zero and replaces its last value by F_a(b), giving the formula. It depends only on the equality-prefix length, last gap and position residue, so the prior residue automaton needs no historical state beyond its current vertex.

| Unit wheel | Cap 5 | Cap 8 | Cap 11 | Cap 14 | Cap 17 |
|---|---|---|---|---|---|
|105|32 / 32 / 32|36 / 37 / 38|∞|∞|∞|
|1155|22 / 23 / 24|26 / 27 / 28|140 / 141 / 142|∞|∞|
|15015|21 / 21 / 21|26 / 27 / 28|74 / 75 / 76|133 / 134 / 135|133 / 134 / 135|

Each entry is the sharp largest length under loss ≤0 / ≤1 / ≤2. For instance, beyond 21 gaps on the 13# wheel with cap 5, the edge-drive bound is lower by **at least three** units. On 11# the near-extremal prefix can extend by repeating its final half-gap 3 twice (not forbidden modulo 3), paying exactly one unit per extra fold. These are permitted residue tapes, not necessarily consecutive primes or wheel-survivor streams. As in the [exposed-edge argument](https://github.com/eliottcassidy2000/math/blob/aff0dbc38619fed382f99d91d0792944d6e6597f/research/littlewood-gilbreath-sharp-aperiodic-single-gap-edge-threshold.md), even a sharp right-edge drive bound does not by itself reach the prime-2 wall.

The [common suffix atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/4f81f2f31a2f82200acdf1d380662eaba16dad12/abstract-concepts/phase-keys-and-common-suffix-masks.md) gives the related Collatz construction: once a prefix carries a certified invariant, restrict the actual final-word choices jointly rather than optimizing each late measurement on a different tape. Compare the prime-gap fold in [Odlyzko's primary note](https://www-users.cse.umn.edu/~odlyzko/doc/arch/gilbreath.conj.pdf).

```js
const output=(()=>{
function edge(g){let b=0;for(let n=g.length;n>0;n--){b+=g[0];g=g.slice(1).map((z,j)=>Math.abs(z-g[j]));}return b;}
function horizon(P,G){
 const C=G-2, ok=r=>[3,5,7,11,13].every(p=>P%p||r%p);
 let S=new Map();
 for(let r=0;r<P;r++) {
  let a=(r+G)%P,b=(a+1)%P;
  if(ok(r)&&ok(a)&&ok(b))S.set(b*G,{x:r,w:[G,1]});
 }
 const best=[null,null,null],seen=new Set();
 for(let n=2;S.size;n++) {
  let key=[...S.keys()].sort((a,b)=>a-b).join(",");
  if(seen.has(key))return null;
  seen.add(key);
  let T=new Map();
  function add(x,w,d) {
   for(let j=d;j<3;j++) if(!best[j]||best[j].n<w.length)best[j]={n:w.length,d,x,w};
  }
  for(const [id,{x,w}] of S) {
   add(x,w,0);
   const r=Math.floor(id/G),g=id%G+1;
   for(let u=1;u<=G;u++) {
    const z=(r+u)%P;
    if(!ok(z))continue;
    let d1=Math.abs(u-g), a=Math.abs(d1-1);
    if(a===0)T.set(z*G+u-1,{x,w:[...w,u]});
    if(n<3||a>2)continue;
    add(x,[...w,u],a);
    for(let v=1;v<=G;v++) {
     if(!ok((z+v)%P))continue;
     let b=Math.abs(Math.abs(v-u)-d1);
     for(let k=0;k<n-2;k++)b=Math.abs(a-b);
     let d=a+C-Math.abs(C-a-b);
     add(x,[...w,u,v],d);
    }
   }
  }
  S=T;
 }
 return best;
}
const ans=[];
for(const P of [105,1155,15015]){
 const line=[];
 for(const G of [5,8,11,14,17]){
  const x=horizon(P,G);
  if(x && x.some(z=>(G-2)*z.n+3-edge(z.w)!==z.d))throw Error(JSON.stringify({P,G,x}));
  line.push(x);
 }
 ans.push(line);
}
return ans;
})();
console.log(output.map(x=>x.map(y=>y?.map(z=>z.n)??"infinity")));
```
