# The fourth reset endpoint creates branching, but that branch cannot stay prime

The [top-three automaton](https://github.com/eliottcassidy2000/math/blob/f005e04f05f16c71e079ee382e3eb4f263f72f05/research/gilbreath-top-three-reset-rails-periodic-and-composite.md) forces eventual periodicity when the entire reset interval stays complete. The fourth endpoint changes the symbolic dynamics: the eleven-mark screen has one genuine branching component. Nevertheless **no strictly increasing infinite prime rail from any complete seed can stay complete using only the top four endpoints**. This is distinct from the [finite prime tree from (2,3)](https://github.com/eliottcassidy2000/math/blob/6cc984c297eb1c99620c21a3cf2c6dd73921ca3f/research/ramanujan-gilbreath-complete-prime-rails-top-eight-extinction.md).

## Fourth-control rule

Use wall-outward even driver halves x_j and prefixes s_i=Σ_(j<i)x_j. The append is q=p+2(A+e) with total A and control e∈{1,0,−1,−2}. For the fourth choice e=−2, at every position with s_i≥2 the new entry is s_i−2: the outer folds simply subtract until then. At the first crossing of 2, the driver crossed is either 1 or 2 from preceding sum 1, because completeness forces the first positive driver to be 1 and the next to be at most 2. Folding back across that driver gives 1, and across the preceding 1 gives 0; intervening zeros preserve those values. Therefore for complete old states the exact local rule is
```
 x'_i = s_i            if s_i=0 or 1,
 x'_i = s_i−2          if s_i≥2.
```
Strictness of the append ensures A>2 in that case. As before, the other three choices use |s_i+e|. Thus the first k positions after k updates depend only on the last k controls, not the seed.

## Exhaustive eleven-mark automaton

Code 0,1,2,3 for +1,0,−1,−2. Keep a control word if its determined prefix passes the complete inequalities at each step of growing known length. Overlap successive words by ten symbols. Every true complete rail is a path in this graph; accepting a path in this finite screen does not assert that all untested, deeper inequalities hold.

There are 214,658 states. Eighteen recurrent strongly connected components are simple cycles with periods at most eight. The only other recurrent component has exactly 2,048 states and 4,096 internal arrows: it consists of the full binary shift on symbols 1 and 3, i.e. controls 0 and −2. An infinite path eventually remains in one recurrent component.

* **Branching component.** In either of its two controls, the first nonzero entry (necessarily 1) moves exactly one place outward. Both row length and leading-zero count increase by one, so the number of positions after trimming the zeros is a constant d. Completeness gives total A≤2^d−1. Hence the positive endpoint increments are bounded by a fixed number. No strictly increasing prime-valued tape can have bounded jumps indefinitely: arbitrarily long composite intervals occur by the factorial construction, and an unbounded increasing tape cannot cross them. This rules out the branching component without claiming its schedules are periodic.
* **Simple cycles.** Each yields an eventually periodic control word. The replay checks that just before any negative control in those cycles the first **four** positions accumulate at least 1 (for −1) or 2 (for −2). The correction to the affine prefix map s_i+e is +2 only before that small threshold, and is itself determined by recent controls. Thus the forcing is eventually periodic with finite spatial support. The [generating-function argument for reflected controls](https://github.com/eliottcassidy2000/math/blob/f005e04f05f16c71e079ee382e3eb4f263f72f05/research/gilbreath-top-three-reset-rails-periodic-and-composite.md) applies unchanged: it needs only that property, not e≥−1. The endpoint series is rational with the same denominator factors, so modulo any sufficiently large prime it is eventually periodic. A later prime value then repeats as a proper divisor of infinitely many endpoints.

No step proves that actual consecutive primes ever stay inside this top endpoint range.

## Exact replay

```js
const graph=k=>{
const mod=4**(k-1);const live=new Set();
function dfs(x,w,n){if(n===k){live.add(w);return;}for(let c=0;c<4;c++){let s=0,u=1,Y=[],ok=true;for(let j=0;j<=x.length;j++){const y=c===3?(s>1?s-2:s):Math.abs(s+1-c);if(y>u){ok=false;break;}Y.push(y);u+=y;s+=x[j]??0;}if(ok)dfs(Y,4*w+c,n+1);}}
dfs([],0,0);
const out=w=>[0,1,2,3].map(c=>4*(w%mod)+c).filter(x=>live.has(x));
const rev=w=>[0,1,2,3].map(c=>c*mod+(w>>2)).filter(x=>live.has(x));
const done=new Set(),top=[];for(const w of live){if(done.has(w))continue;const s=[[w,0]];done.add(w);while(s.length){const a=s.at(-1),N=out(a[0]);if(a[1]<N.length){const h=N[a[1]++];if(!done.has(h)){done.add(h);s.push([h,0]);}}else{top.push(a[0]);s.pop();}}}
const R=[];done.clear();while(top.length){const w=top.pop();if(done.has(w))continue;const s=[w],c=[];done.add(w);while(s.length){const v=s.pop();c.push(v);for(const h of rev(v))if(!done.has(h)){done.add(h);s.push(h);}}
const sc=new Set(c), nE=c.reduce((a,b)=>a+out(b).filter(j=>sc.has(j)).length,0);if(nE)R.push([c.length,nE,c.slice(0,5).map(x=>x.toString(4).padStart(k,'0')),c.every(x=>/^[13]+$/.test(x.toString(4).padStart(k,"0")))]);}
return {k,n:live.size,cyclic:R.length,cycles:R.filter(([n,e])=>n===e).map(([n,e,w])=>{const x=w[0].slice(0,n);return [...x].map((_,i)=>x.slice(i)+x.slice(0,i)).sort()[0]}),non:R.filter(([n,e])=>n!==e).slice(0,20)};
};
const a=graph(11);
if(a.n!==214658||a.cyclic!==19||a.non.length!==1||
 a.non[0][0]!==2048||a.non[0][1]!==4096||!a.non[0][3]||
 a.cycles.length!==18||Math.max(...a.cycles.map(w=>w.length))!==8)throw Error("recurrent graph");
for(const w of a.cycles)for(let j=0;j<w.length;j++){
 const c=+w[j];if(c<2)continue;let x=[];
 for(let t=j-11;t<j;t++){const e=+w[(t%w.length+w.length)%w.length];let s=0,Y=[];for(let i=0;i<=x.length;i++){Y.push(e===3?(s>1?s-2:s):Math.abs(s+1-e));s+=x[i]??0;}x=Y;}
 if(x.slice(0,4).reduce((u,v)=>u+v,0)<c-1)throw Error("correction width");
}
```
