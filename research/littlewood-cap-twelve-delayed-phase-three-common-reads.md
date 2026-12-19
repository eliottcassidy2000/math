# Three common reads before phase disclosure, but not four

In the [cap-twelve wheel](https://github.com/eliottcassidy2000/math/blob/5ef984bf3e46ff9e57f0cc29664651f7bf24a835/research/euler-cap-twelve-wheel-sharp-admissible-164-gaps.md), there are 32 normalized 165-point shapes. The [prepared-pool work](https://github.com/eliottcassidy2000/math/blob/647642566bf9dde3a42285940996584665c90ec7/research/euler-cap-twelve-shared-first-read-extension.md) asked for a common first query before knowing whether the starting phase will be supplied. Now delay the phase decision for an entire initial part of the tree. Before disclosure the strategy sees only physical answers. After disclosure it must finish in at most five total reads if phase is supplied, or six if it is withheld.

**Three reads can be shared, and four cannot, even with all 165 sites available.** The following twelve-site pool suffices for three:

    12, 23, 31, 52, 62, 90, 86, 107, 129, 132, 149, 158

First read 90 and 86. Third read 129 when those answers differ, and 52 when they agree. Then take the appropriate continuations. The earlier displayed thirteen-site common-first pool (the installed ten plus 0,17,60) cannot share even its second read at the two deadlines. No claim is made that twelve is minimum for the three-read delay task.

## Why the state is two halves

Take a balanced first column m. After its answer, the phase-unsupplied model has just one candidate phase per normalized shape; the supplied model knows which of the two sets m and its complement contains the shape (interchange the names if the first answer changes). Let a,b be the surviving subsets of these two sets. A common subsequent site j splits both by the relative column V[j] XOR m. The supplied cases have individually tight information budgets, so a permissible common split must bisect a and b **separately**, not merely their union. The unsupplied case is then bisected as well. After disclosure the ordinary columns solve each of a,b separately and relative columns solve their union. Each tight continuation is an exhaustive balanced-split search. At fixed first column and first answer the two subsets are determined by their union; the order of earlier queries need not be retained because those columns are constant on the relevant surviving states.

## Replay

Start with A from the [pinned wheel generator](https://github.com/eliottcassidy2000/math/blob/ec977d6167f6b2eb034eeda5725d57628e0c2471/research/gauss-gilbreath-cap-twelve-raw-window-61-wheel-bound.md), continued as in the admissible 164-gap result above. The generator gives the same 32 shapes already at prime 61. Build the mod-4 high-bit masks as follows.

```js
const W=[...A.values()];
if(W.length!==32||W.some(w=>w.length!==165))throw Error("wheel");
const V=Array.from({length:165},(_,j)=>W.reduce((s,w,i)=>s|((w[j]>>1&1)<<i),0));
const pc=x=>{let n=0;while(x){x&=x-1;n++;}return n;};
const norm=x=>x&1?~x:x;
function search(sites,goal){
 const Q=[...new Map(sites.map(j=>[norm(V[j]),j])).values()].map(j=>[j,V[j]]);
 function continuations(mask){
   const memo=new Map();
   return function f(s){
     const n=pc(s);if(n<=1)return true;
     if(memo.has(s))return memo.get(s);
     for(const [j,m] of Q){
       const z=s&(m^mask);
       if(2*pc(z)===n&&f(z)&&f(s^z)){memo.set(s,true);return true;}
     }
     memo.set(s,false);return false;
   };
 }
 const easy=continuations(0),out=[];
 for(const [p,m] of Q){
   if(pc(m)!==16||!easy(m)||!easy(~m))continue;
   const hard=continuations(m);if(!hard(-1))continue;
   const memo=new Map();
   function common(a,b,k){
     if(!k)return [];
     const n=pc(a),key=(a|b)+":"+k;
     if(memo.has(key))return memo.get(key);
     for(const [j,v] of Q){
       const aa=a&(v^m),bb=b&(v^m);
       if(2*pc(aa)!==n||2*pc(bb)!==n)continue;
       if(!easy(aa)||!easy(a^aa)||!easy(bb)||!easy(b^bb)||
          !hard(aa|bb)||!hard((a^aa)|(b^bb)))continue;
       const l=common(aa,bb,k-1),r=l&&common(a^aa,b^bb,k-1);
       if(r){const z=[j,l,r];memo.set(key,z);return z;}
     }
     memo.set(key,null);return null;
   }
   const t=common(m,~m,goal-1);if(t)out.push([p,t]);
 }
 return out;
}
const all=Array.from({length:165},(_,i)=>i);
const dense=[12,23,31,52,62,90,86,107,129,132,149,158];
const installed=[57,31,132,11,156,149,23,107,69,95,0,17,60];
const wanted=JSON.stringify([90,[86,[129,[],[]],[52,[],[]]]]);
if(search(all,4).length||!search(dense,3).some(t=>JSON.stringify(t)===wanted)||
   search(installed,2).length)throw Error("delay counts");
```

This is a finite audit on admissible shapes, not a reconstruction of actual long prime windows and not a Rule 30 prediction.
