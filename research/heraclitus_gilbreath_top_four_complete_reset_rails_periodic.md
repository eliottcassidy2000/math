# The top four complete Gilbreath reset endpoints also force composites

Extend the [top-three periodicity proof](https://github.com/eliottcassidy2000/math/blob/f005e04f05f16c71e079ee382e3eb4f263f72f05/research/gilbreath-top-three-reset-rails-periodic-and-composite.md) to S−5, the fourth odd endpoint below the ceiling S+1. An infinite strictly increasing tape keeping the **whole reset interval** complete and choosing only among the top four eventually uses periodic controls of period at most 8. Such a tape cannot be all prime, from **any complete seed**, not just (2,3). Compare the separate [finite top-eight search from (2,3)](https://github.com/eliottcassidy2000/math/blob/6cc984c297eb1c99620c21a3cf2c6dd73921ca3f/research/ramanujan-gilbreath-complete-prime-rails-top-eight-extinction.md).

As in the top-three model write the half-height right edge from the wall outward as x, with A=Σx and control e∈{−2,−1,0,1}; the next endpoint is p+2(A+e). Put P_i=Σ_{j<i}x_j. The new half-height vector is |P_i+e| as before, **except for e=−2 and P_i=0**, when the new entry is 0. To verify the exception, completeness forces the first positive old driver from the wall to equal 1. For a strict append at e=−2 the incoming half-height is A−2>0. While the remaining prefix sum is at least 2, each fold subtracts its driver. Once that sum is 1, the new half-height is 1. It stays 1 through any zeros and the innermost unit driver sends it to 0, so it stays 0 for the entire remaining zero prefix. This also proves that the chosen endpoint itself preserves height 1. Globally preserving the interval is stronger and still tests every marked driver against 1 plus the preceding sum.

## Why shallow branching does not survive

After k moves the first k half-heights depend only on the last k controls. Use the four symbols 0,1,2,3 for e=−2,−1,0,1, respectively. The replay builds the necessary overlap graph, discards nonrecurrent components, and lifts each unresolved recurrent component by a further coordinate. An infinite sequence eventually lives in one recurrent component at each stage. A component that is already a cycle hence only needs checking against the final depth-11 screen. At depth nine a full binary component on symbols 0 and 2 persists, and the two remaining nonsimple branches at depth ten have respectively 40 states with 49 arrows and 44 states with 52 arrows. At depth eleven these last two branches have only cycles. Of the 20 candidate cycles peeled off in the process, exactly 18 survive all their shifted depth-eleven screens. The longest word is 01021011. This is a necessary list, not a claim each period has a complete realization of arbitrary size.

The binary component is different: the number of leading zeros grows by one at every control in {−2,0}. Remove that zero prefix. The surviving vector v starts at 1, has **fixed length**, and its update is v'_i=|e+Σ_{j≤i}v_j|. Its first five entries, if they exist, evolve by the same prefix rule. There are just 612 complete marked prefixes of length five beginning at 1; even ignoring the strict-append condition, their directed graph has no cycles. Thus any infinite binary tail has length at most four after removing its zeros. In lengths 1,2,3,4 the strict transition graph has respectively one simple cycle of length 1,2,4,4, as checked by the replay. The normalized cycle makes increments 2(A+e) periodic; consequently every prime on such a strictly increasing tail recurs as a divisor in the corresponding arithmetic progression.

For every other surviving periodic word, the correction to the linear prefix update is +2 where e=−1 and P_i=0, or where e=−2 and P_i<2. The periodic local state determined by the last eleven controls shows the latter corrections only occur at positions at most 3, by checking each phase before symbol 0. For e=−1, the zero-prefix length is bounded because the schedule has a recurring ±1. So corrections are bounded in position and periodic, and the [original rational generating function argument](https://github.com/eliottcassidy2000/math/blob/f005e04f05f16c71e079ee382e3eb4f263f72f05/research/gilbreath-top-three-reset-rails-periodic-and-composite.md#eventually-periodic-controls-force-composite-returns) applies with period at most eight. Its finite recurrence is invertible modulo sufficiently large primes, forcing every sufficiently late prime value to recur as a divisor. This rules out an infinite prime tape in the stated model, not the actual prime-2 wall, which can select farther inside the interval.

## Replay

```js
function transition(x,e,k){let s=0;return [0,...x].slice(0,k).map(a=>{s+=a;return e===-2&&s===0?0:Math.abs(s+e);});}
const good=x=>{let c=1;for(const a of x){if(a>c)return false;c+=a;}return true;};
function decode(w){return [...w].map(k=>+k-2);}
function test(w){let x=[];for(const e of decode(w))x=transition(x,e,w.length);return good(x);}
function scc(V,k){
 const seen=new Set(), order=[];
 const out=w=>[0,1,2,3].map(i=>w.slice(1)+i).filter(v=>V.has(v));
 const inc=w=>[0,1,2,3].map(i=>i+w.slice(0,-1)).filter(v=>V.has(v));
 for(const w of V)if(!seen.has(w)){
  let ss=[[w,out(w),0]];seen.add(w);
  while(ss.length){const a=ss.at(-1);if(a[2]===a[1].length){order.push(a[0]);ss.pop();continue;}const v=a[1][a[2]++];if(!seen.has(v)){seen.add(v);ss.push([v,out(v),0]);}}
 }
 seen.clear();const C=[];
 while(order.length){const w=order.pop();if(seen.has(w))continue;const Q=[w],comp=new Set([w]);seen.add(w);
 while(Q.length){const a=Q.pop();for(const b of inc(a))if(!seen.has(b)){seen.add(b);comp.add(b);Q.push(b);}}
 const es=[...comp].reduce((s,w)=>s+out(w).filter(x=>comp.has(x)).length,0);if(es)C.push([comp,es]);}
 return C;
}
function run(){
 let V=new Set(["0","1","2","3"]),periods=new Set();
 for(let k=2;k<=19;k++){
   let W=new Set();for(const w of V)for(const b of "0123"){const u=w+b;if(V.has(u.slice(1))&&test(u))W.add(u);}
   let Y=new Set(),log=[];
   const comps=scc(W,k);
   for(const [a,e] of comps){const w=[...a][0];
    if([...a].every(w=>!/[13]/.test(w))){log.push(['binary',a.size,e]);continue;}
    if(a.size===e){
      let v=w,word="";do{word+=v[0];v=[0,1,2,3].map(i=>v.slice(1)+i).find(u=>a.has(u));}while(v!==w);
      const canon=[...word].map((_,i)=>word.slice(i)+word.slice(0,i)).sort()[0];
      periods.add(canon);log.push(['cycle',canon]);continue;
    }
    log.push(['branch',a.size,e]);for(const u of a)Y.add(u);
   }
   if(k===11&&Y.size)throw Error('unresolved branch');V=Y;if(!V.size)break;
 }
 return [...periods].sort();
}
function periodicState(w,r,k){
 const s=Array.from({length:k},(_,i)=>w[(r+i+(k+1)*w.length-k)%w.length]).join("");
 let x=[];for(const e of decode(s))x=transition(x,e,k);return x;
}
const periodic=run().filter(w=>[...w].every((_,r)=>good(periodicState(w,r,11))));
if(periodic.join(',')!=="001,0021,01,01021011,011,021,0211,0223,03,0313,1,1112,112,12,1223,13,23,3")throw Error('cycle list '+periodic);
for(const w of periodic)for(let r=0;r<w.length;r++)if(w[r]==="0"&&periodicState(w,r,11).slice(0,4).reduce((a,b)=>a+b)<2)throw Error('correction support');
function normalGraph(n,strict){
 const V=new Map();
 function go(x,s){if(x.length===n){V.set(x.join(','),x);return;}for(let a=0;a<=s+1;a++)go(x.concat(a),s+a);}
 go([1],1);const O=new Map(),inD=new Map([...V].map(([k])=>[k,0]));
 for(const [k,x] of V){
  const a=[];for(const e of [0,-2]){let S=0;const y=x.map(v=>Math.abs((S+=v)+e)).join(',');
   if((!strict||S+e>0)&&V.has(y)){a.push(y);inD.set(y,inD.get(y)+1);}}
  O.set(k,a);
 }
 const Q=[...V.keys()].filter(k=>!inD.get(k));
 for(let i=0;i<Q.length;i++)for(const j of O.get(Q[i]))if(inD.set(j,inD.get(j)-1).get(j)===0)Q.push(j);
 // Zero remaining means no cycles. Otherwise count expected recurrent nodes by intersecting with
 // the reverse trim; this also ensures there are no branching edges inside the cyclic remainder.
 let rem=new Set([...V.keys()].filter(k=>inD.get(k)>0)), change=true;
 while(change){change=false;for(const k of rem)if(!O.get(k).some(j=>rem.has(j))){rem.delete(k);change=true;}}
 if([...rem].some(k=>O.get(k).filter(j=>rem.has(j)).length!==1))throw Error('normal branching');
 return rem.size;
}
if([1,2,3,4].map(n=>normalGraph(n,true)).join()!=="1,2,4,4"||normalGraph(5,false)!==0)throw Error('normal graph');
console.log(periodic);

```
