# Trace seeds across a return tower: local perfectness can miss a global seed

[Shannon's trace budget](shannon_marked_binomial_return_socle_perfect_trace_20261212.md) counts minimal trace generators at one level, and [Hadamard's registry](hadamard_marked_frobenius_trace_registry_20261212.md) keeps the actual arrows. Together they give an exact new invariant: the number of trace directions that must be supplied somewhere in a finite tower if all others are to be generated using its inclusion and trace arrows. This is a finite gluing calculation rather than an absolute shtuka.

Use the binomial return chart
\[
 B_\ell=K[t,Y_i]/(t^\ell,Y_i^{N_i}-t^{s_i},Y_i^{k_i})
\]
with fixed exponents and positive lengths \(\ell\), using \(s_i=\infty\) for zero wrap. Put \(\mathfrak m=(t,Y_i)\) and
\[
 T_\ell=B_\ell^\vee/\mathfrak m B_\ell^\vee
       =\operatorname{Soc}(B_\ell)^\vee.
\]
An element of \(T_\ell\) is a generator class, not itself a chosen perfect pairing. Generating these quotient spaces suffices for module generation at every level by Nakayama.

For an increasing finite ladder of lengths, allow trace seeds at arbitrary listed levels and transport them through duals of the coefficient reduction \(\pi:B_{\ell'}\to B_\ell\) and the coefficient shift \(\iota:B_\ell\to B_{\ell'}\), \(x\mapsto t^{\ell'-\ell}x\). These are maps of modules over the common marked coefficient and spatial ring. Nonzero normalizations by units only rescale basis arrows below.

## Two literal transports on minimal generator classes

Use the socle-height notation of Shannon's theorem. Let S be saturation before \(\ell\) is imposed, i.e. \(\min_i\lceil k_i/N_i\rceil s_i\); the terminal height is \(L_\ell=\min(\ell,S)\). Let F be the distinct positive pre-saturation box-drop heights \(\alpha_i=q_i s_i<S\) of axes with nonzero remainder \(r_i=k_i\bmod N_i\). Let \(H_\ell\) be the actual socle-height set of that level, including its terminal height and excluding a rescued final drop as in Shannon's theorem. Any occurrence of a height h has identical spatial corner exponents.

* The **up arrow** \(U=\pi^\vee:T_\ell\to T_{\ell'}\) copies a basis direction at height h exactly when h belongs to both \(H_\ell\) and \(H_{\ell'}\), and is zero on it otherwise. This is dual to monomial projection on socles.
* The **down arrow** \(D=\iota^\vee:T_{\ell'}\to T_\ell\) can only carry terminal to terminal, with rank one precisely when \(\ell'\le S\) and \(F\cap[\ell,\ell')\) is empty. At any subterminal socle height h the spatial corner already vanished under one extra t at a fixed box drop, so shifting kills it regardless of later truncation. The terminal corner shifts intact exactly if saturation is not passed and no side of the box shrinks along the way.

In particular \(DU=UD=0\) for different lengths: either composite before taking generator classes is multiplication by \(t^{\ell'-\ell}\), which dies modulo \(\mathfrak m\). An agreement of perfect traces at the two local levels cannot make the two transport arrows inverse.

## Exact generator count for any chosen ladder

Make one vertex for every basis height at every listed level. Join vertices by the nonzero U and D arrows between adjacent listed levels. Every vertex has **at most one incoming arrow**: a subterminal one can only receive U; an unsaturated terminal can only receive D from the next level, since the preceding level cannot already have its larger height; a saturated terminal can only receive U. A terminal exactly at saturation follows the latter rule for incoming arrows (no strictly greater level transports down to it). There is no directed cycle: U preserves the height value while increasing the level, and D strictly decreases the height value. This gives a directed forest.

**The minimum number of seeds is the number of indegree-zero vertices of this forest.** For sufficiency take one seed at each root and transport along arrows. For necessity, at a root direction every nontrivial transported image at that vertex has coefficient zero. The roots at any one level therefore require as many independent local seed projections as their dimension; mixing several root coordinates in one seed cannot save a seed. In particular a direct formula is
\[
 \sum_i |H_{\ell_i}|
 - \sum_i |H_{\ell_i}\cap H_{\ell_{i+1}}|
 - \sum_i \mathbf1_{\{\ell_{i+1}\le S,\ F\cap[\ell_i,\ell_{i+1})=\varnothing\}}.
\]
Adjacent arrows suffice since both same-direction families compose. Direction rescalings from coefficient units do not change the result: on the socle action of a unit is its nonzero residue.

For the **complete ladder \(1,2,\ldots,T\)** the answer simplifies to
\[
 1+\#\{h\in F:h<\min(T,S)\}.
\]
Indeed, each terminal interval of unchanged box before saturation is seeded once, at its right end; a drop's later subterminal direction, if it survives, is just the up continuation of its own terminal at the drop height. After saturation the terminal persists by up arrows. Crucially this counts the final drop **even if rescued** at saturation, because its earlier terminal interval still needs its own seed.

The smallest example is \(Y^2=t,\ Y^3=0\). Every individual level admits a perfect trace: \(B_1=K[Y]/(Y^2)\) and \(B_\ell=K[Y]/(Y^3)\) for \(\ell\ge2\). Nevertheless the tower starting at level 1 needs **two** seeds, at terminal heights 1 and 2. Between 1 and 2 both arrows on minimal trace classes vanish. The trace-section budget can therefore exceed the largest local budget even with no level lacking a perfect trace.

## Replay

The replay literally computes every socle as the common kernel of monomial multiplications, then checks reduction, shift, indegree, and the complete-ladder formula. It tests 104,350 socle transport instances on 3,500 full and 3,500 thinned ladders.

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
function test(N,S,k,ladder){
 const S0=Math.min(...k.map((x,i)=>Math.ceil(x/N[i])*S[i]));
 const drops=[...new Set(k.flatMap((x,i)=>x%N[i]&&Math.floor(x/N[i])? [Math.floor(x/N[i])*S[i]]:[]))].filter(x=>x<S0);
 const P=ladder.map(t=>data(N,S,k,t)),seen=P.map(()=>new Map());let checks=0;
 for(let i=1;i<P.length;i++){
  const low=P[i-1],high=P[i],l=ladder[i-1],L=ladder[i],gap=L-l;
  for(const a of high.A){
   const z=a.join(),lit=low.v.has(z),claim=low.heights.has(a[0]+1);
   if(lit!==claim)throw Error("reduction");if(lit)seen[i].set(z,1);checks++;
  }
  for(const a of low.A){
   const z=[a[0]+gap,...a.slice(1)].join();
   const lit=high.v.has(z),claim=a[0]===l-1&&L<=S0&&!drops.some(x=>x>=l&&x<L);
   if(lit!==claim)throw Error("shift");
   if(lit){const w=a.join();seen[i-1].set(w,(seen[i-1].get(w)||0)+1);if(!high.A.some(a=>a.join()===z))throw Error("not socle");}
   checks++;
  }
 }
 if(seen.some(x=>[...x.values()].some(y=>y>1)))throw Error("not a rooted forest");
 const roots=P.reduce((v,x,i)=>v+x.A.length-seen[i].size,0);
 if(ladder.every((v,i)=>v===i+1)&&roots!==1+drops.filter(x=>x<ladder.at(-1)).length)throw Error("full ladder");
 return [roots,checks];
}
let seed=765881,rnd=n=>{seed^=seed<<13;seed^=seed>>>17;seed^=seed<<5;return (seed>>>0)%n};
let checks=0;
for(let z=0;z<3500;z++){
 const N=Array.from({length:1+rnd(3)},()=>1+rnd(5)),S=N.map(()=>[1,2,3,4,5,Infinity][rnd(6)]),k=N.map(x=>1+rnd(x*4)),all=Array.from({length:1+rnd(18)},(_,i)=>i+1);
 checks+=test(N,S,k,all)[1];
 const L=all.filter(x=>x===1||rnd(3));checks+=test(N,S,k,L)[1];
}
console.log({checks,example:test([2],[1],[3],[1,2,3])});

```
