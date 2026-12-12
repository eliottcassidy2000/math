# Exact trace-seed budget with every marked module comparison

The [coefficient-arrow trace forest](kaczynski_marked_return_tower_exact_trace_seed_budget_20261212.md) counted seeds with only two specified arrows. [Euler's double-annihilator test](euler_return_trace_all_module_arrows_double_annihilator_20261212.md) and [Shannon's two-visible-direction theorem](shannon_return_all_module_arrows_two_visible_trace_seeds_20261212.md) justify a larger category: keep **every** linear comparison preserving the marked coefficient and spatial actions. In this category the exact tower cost has a different, simpler formula; a final wrap can combine two parts of the tower, but a genuine hard drop cannot.

Let \(S_0\) denote the untruncated saturation and let \(\Lambda\) be the increasing list of **distinct effective heights** \(\min(\ell,S_0)\) from the chosen finite ladder of coefficient lengths. Equal effective heights are collapsed since these marked rings are literally the same, with identity module comparisons permitted. Put \(L=\max\Lambda\). As in Shannon's theorem, list the distinct positive box-drop heights \(h<L\). Remove the last drop if it is the unique drop of one axis at that height and its wrap lands at L. This is the rescued drop \(h_*\), if present. The remaining hard drops are \(h_1<\cdots<h_d\). Partition the heights into the half-open integer plateaus
\[
 (0,h_1],\ (h_1,h_2],\ldots,(h_{d-1},h_d],\ (h_d,L].
\]
If there are no hard drops, use one plateau \((0,L]\).

**Theorem.** The minimum number of seed directions, at any listed levels, whose images under all dual marked module comparisons generate the minimal trace directions at every level is
\[
 \#\{\text{plateaus meeting }\Lambda\}
 \;+\;\#\{h_i:h_i\notin\Lambda\}.
\]
On the complete ladder up to L this is **one plus the number of hard drops**. In particular every perfect-trace tower in this binomial category admits one seed when *all* marked module comparisons are allowed, since its top can have no hard drops. Conversely one genuine hard drop forces at least two seeds on the complete ladder. A sparse ladder can require a seed for a hard drop even when its terminal height was never sampled.

## Construct the minimal bank

As before the trace-direction space at one level is the dual of its socle. A comparison upward between these dual spaces is induced by a map from a larger ring to a smaller ring. Every such module map is reduction followed by multiplication by the image of 1, because the larger ring maps surjectively onto the smaller. At the socle it gives, up to a residue scalar, just the copy of a common height. A comparison downward, by Shannon's result, can source lower directions only from the upper terminal, and can distinguish the lower terminal exactly if no drop hard relative to that upper cutoff lies at or above the lower level. It can also source the final rescued subterminal corner when present. The requisite coefficient and wrap comparisons can isolate each visible target separately.

In each occupied plateau choose the terminal trace at its largest listed effective height. In a plateau other than the final one no global rescue occurs within the plateau; there is no drop between its listed members that blocks downward transfer, so the chosen terminal generates all its listed terminal directions. In the final plateau the highest height is L itself. It supplies every terminal in that plateau, even if reaching one crosses the rescued drop, and every occurrence of the rescued subterminal. A hard height h_i that is listed is the greatest listed member of its plateau, and that very seed copies upward to every occurrence of the height as subterminal. Each hard h_i that was **not** listed first appears subterminal at the smallest listed cutoff greater than h_i. Supply that direction once there; it copies to all higher levels. This bank supplies everything.

## Why the count cannot be reduced by mixing seeds

At the greatest listed height of a plateau, its terminal direction cannot come from below: it has a new height. It cannot come from above: a higher level is in a later plateau separated by a hard drop. In particular that drop is still hard in any truncation above it, because a rescue can occur only at the common saturation ceiling and its drop was removed from the hard list. So that terminal coordinate has zero incoming image from any different effective level.

For a skipped hard h_i, its first appearance as subterminal cannot come from below (there is no copy) or from above (the only visible subterminal under downward comparison is a rescued drop). These are distinct zero-incoming coordinates, even when more than one occurs at the same level. Same-level module endomorphisms act by their residue scalars on minimal trace classes, so mixing directions in one seed does not generate more than one independent local projection there. The sum of those zero-incoming dimensions is therefore a lower bound, equal to the constructed budget.

Example: \(Y^2=t,Y^3=0\) has one seed with all comparisons, rather than two with only pure coefficient arrows. With \(X^2=Y^2=t^2,\ X^3=Y^3=0\), the hard drop at 2 is simultaneous. The full ladder through 4 needs two seeds. Using only cutoffs 1 and 4 instead needs **three**: one for each occupied plateau and a separate seed for the missed height 2 appearing at the top. In particular deleting a comparison chart can increase the number of external seeds even though fewer charts need to be supplied.

## Audit

The replay calculates every socle monomial literally, tests all annihilator monomial multipliers, and compares the count of zero-incoming basis directions with the stated formula. It covers 2,000 thinned ladders, 8,843 proper pairs of effective cutoffs, and 106,695 multiplier products. This models local marked transport, not an absolute shtuka.

```js
function vertices(N,S,k,L) {
 const out=new Map();
 function go(w){
  if(w.length<N.length){for(let i=0;i<N[w.length];i++)go([...w,i]);return;}
  let h=L;
  for(let j=0;j<N.length;j++){const z=Math.ceil((k[j]-w[j])/N[j]);h=Math.min(h,z?z*S[j]:0);}
  for(let a=0;a<h;a++)out.set([a,...w].join(),[a,...w]);
 }
 go([]);return out;
}
function realSoc(N,S,V){
 return [...V.values()].filter(w=>{
  const t=w.slice();t[0]++;
  if(V.has(t.join()))return false;
  for(let j=0;j<N.length;j++){
   const a=w.slice();if(++a[j+1]===N[j]){a[j+1]=0;a[0]+=S[j];}
   if(V.has(a.join()))return false;
  }
  return true;
 });
}
function data(N,S,k,L){
 const v=vertices(N,S,k,L),A=realSoc(N,S,v);return {A,v,heights:new Set(A.map(a=>a[0]+1))};
}
function allArrows(N,S,k,ladder){
 const cap=Math.min(...k.map((x,i)=>Math.ceil(x/N[i])*S[i]));
 const lev=[...new Set(ladder.map(x=>Math.min(x,cap)))],L=lev.at(-1);
 const Q=lev.map(x=>data(N,S,k,x)),rr=Q.map(x=>new Set(x.A.map(a=>a.join())));
 let checks=0,rankchecks=0;
 function mul(a,b){
  const out=a.map((v,i)=>v+b[i]);
  for(let j=0;j<N.length;j++){const q=Math.floor(out[j+1]/N[j]);if(q)out[0]+=q*S[j];out[j+1]%=N[j];}
  return out.join();
 }
 for(let i=0;i<lev.length;i++)for(let j=i+1;j<lev.length;j++){
  const l=lev[i],A=Q[i],B=Q[j];let vis=0;
  const Bsoc=new Set(B.A.map(a=>a.join()));
  const J=[...B.v.values()].filter(([h,...u])=>!B.v.has([h+l,...u].join()));
  for(const a of A.A){
   let ok=false;
   for(const b of J){const x=mul(a,b);
    if(B.v.has(x)){if(!Bsoc.has(x))throw Error("arrow does not carry socle");ok=true;}
    checks++;
   }
   if(ok){rr[i].delete(a.join());vis++;}
  }
  if(vis>2)throw Error("pair rank");
  for(const b of B.A)if(A.v.has(b.join()))rr[j].delete(b.join());
  rankchecks++;
 }
 const drops=new Map();
 k.forEach((x,i)=>{const h=Math.floor(x/N[i])*S[i];if(x%N[i]&&h>0&&h<L){if(!drops.has(h))drops.set(h,[]);drops.get(h).push(i);}});
 const H=[...drops.keys()].sort((a,b)=>a-b),last=H.at(-1),I=drops.get(last);
 if(I?.length===1&&last+S[I[0]]===L)H.pop();
 const occ=new Set(lev.map(x=>H.filter(h=>h<x).length));
 const want=occ.size+H.filter(h=>!lev.includes(h)).length,observed=rr.reduce((c,s)=>c+s.size,0);
 if(want!==observed)throw Error(JSON.stringify({N,S,k,ladder,lev,want,observed,hard:H}));
 return [observed,rankchecks,checks];
}
let seed=555212,rnd=n=>{seed^=seed<<13;seed^=seed>>>17;seed^=seed<<5;return (seed>>>0)%n;};
let pairs=0, products=0;
for(let z=0;z<2000;z++){
 const N=Array.from({length:1+rnd(3)},()=>1+rnd(4)),S=N.map(()=>[1,2,3,4,Infinity][rnd(5)]),k=N.map(x=>1+rnd(x*3)),L=Array.from({length:2+rnd(12)},(_,i)=>i+1).filter(x=>x===1||rnd(3));
 const [,p,a]=allArrows(N,S,k,L);pairs+=p;products+=a;
}
console.log({pairs,products,rescued:allArrows([2],[1],[3],[1,2,3])[0],hard:allArrows([2,2],[2,2],[3,3],[1,4])[0]});

```
