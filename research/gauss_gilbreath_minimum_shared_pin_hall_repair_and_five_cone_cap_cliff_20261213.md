# Shared exact readings repair the private-pin Hall obstruction

Start from [the one-pin colouring and cross-owner seam](https://github.com/eliottcassidy2000/math/commit/55605fa26c552026c9c81befc6422910d751e20d7), [the cap cliff](https://github.com/eliottcassidy2000/abstract-structures/commit/5758e1b3db8124956c31432a50edb00353fc3627) and [the knight-tour Hall seam](https://github.com/eliottcassidy2000/math/commit/9f5abf3a3b675219e5303b478c4c017ce6c26b77). A source index can be broadcast once to all cones, or kept private to only one cone. The objective in this note minimizes the number of broadcast positions first, then the number of private pins; it is not a triangle-area calculation or a prime-consecutiveness claim.

## Exactly which supply cuts must get a broadcast

Suppose each nontrivial cone i needs just one exact pin from a finite allowed menu S_i (possibly many alternative singleton pins, never a longer certificate). If S_i meets the public set B, its demand is discharged. Otherwise it needs a private matched site. Give source site j private capacity c_j (one in the disjoint-read model). Then B works **if and only if it meets every source set J with**
```
number of cones i with S_i contained in J > sum_(j in J) c_j.
```
If such a set J avoids B, all those cones still need private pins in J, which is impossible. Conversely apply capacitated Hall to any finite family of remaining cones. Its union of menus contains no broadcast site; if Hall fails, that union is one of the sets J in the display. For infinite, countably many cones with finite menus, the finite Hall tests suffice by compactness of the private assignments (or the finitely branching choice tree). A cone certifiable without any pin is omitted.

**When the allowed menus are intervals, every relevant J can be tested as an interval.** Decompose a set J into its consecutive runs. Every menu contained in J lies wholly in a single run; if total demand exceeds total capacity, at least one run already has too much demand. Thus minimize the broadcasts by stabbing *overloaded intervals*. For unit broadcast prices, scan by earliest right endpoint and select that endpoint of the first not already stabbed interval. The chosen intervals are pairwise disjoint, so they also certify the exact minimum count. With arbitrary nonnegative prices, a shortest path suffices on ordered potential broadcast sites with sentinels 0 and N+1: the arc a→b is allowed exactly when (a,b) contains no overloaded interval, and costs the price of b (zero at the final sentinel). Its visited interior vertices are the broadcasts. These reductions require interval **menus**, not merely triangular dependency cones with interval bases; actual menus can have holes or require multi-pin sets.

## Actual cap cliff on five marked consecutive-prime cones

Take cones [21,28], [22,29], [23,30], [24,32], [31,35] on the same half-gap convention (3→5 at zero). Publish modular colors and apply the local prime-tuple wheel admissibility test; do not assume any alternative actually occurs as consecutive primes. Enumerating all invalid completions in each capped cone gives the exact inclusion-minimal hitting menus. For multi-pin menus, choose one menu element per cone after subtracting broadcast pins; the remaining private sets must be pairwise disjoint. Exhaust over the 15 physical positions [21,35]. The verified lexicographic costs (broadcast, private) are:

| cap | colours mod 5 | colours mod 6 |
|---:|:---:|:---:|
| individual actual caps | (1,2) | (0,1) |
| 7 | (1,4) | (0,2) |
| 8 | (1,5) | (3,4) |
| 9 | (1,8) | (3,7) |
| 10 | (1,9) | (3,8) |
| 11 | (1,9) | (3,9) |
| 12 | (3,7) | (3,9) |

At cap 8, mod 5 can publish **only index 26** and then privately read 23,24,31,33,35. For mod 6, every optimal broadcast set is **exactly {25,27,29}**. One witness gives A private 23, B private 28, E no private pin, C private 24, D private 31. This is an explicit crossing of two modular choices that are not nested refinements: mod 6 makes the small-cap seam cheaper, mod 5 the cap-eight public seam cheaper. For the separate cross-owner pair sharing 60, the Hall example is two singleton menus both equal to {60}, so broadcasting exactly that position repairs it.

The change sets are computed against the actual prime input tape. This gives an exact finite shared/private budget and an exact infinite Hall criterion in the one-pin model; it does not establish uniformly small menus, interval menus, or any all-prime height bound.

## Replay
```js
let ps=[];
for(let p=2;p<=500;p++)if(ps.every(q=>q*q>p||p%q))ps.push(p);
const g=ps.slice(1,-1).map((p,i)=>(ps[i+2]-p)/2);
const intervals=[[21,28],[22,29],[23,30],[24,32],[31,35]];
const top=intervals.map(([a,b])=>g.slice(a,b+1));
function apex(a){
  while(a.length>1)a=a.slice(1).map((v,i)=>Math.abs(v-a[i]));
  return a[0];
}
function menu(a,m,H){
  const cap=H||Math.max(...a), bad=new Set();
  function go(v,mask){
    const i=v.length;
    if(i<a.length){
      for(let x=a[i]%m||m;x<=cap;x+=m)go(v.concat(x),mask|((x!==a[i])<<i));
      return;
    }
    if(apex(v)>1)return;
    let t=0; const points=[0,...v.map(x=>t+=2*x)];
    if(ps.filter(p=>p<=points.length).some(p=>new Set(points.map(x=>x%p)).size===p))return;
    bad.add(mask);
  }
  go([],0);
  const out=[];
  for(let p=0;p<(1<<a.length);p++)
    if([...bad].every(x=>x&p)&&out.every(x=>(x&p)!==x))out.push(p);
  return out;
}

function pop(v){let n=0;while(v){v&=v-1;n++}return n}
function opt(H,m,cs){
 const menus=cs.map(i=>menu(top[i],m,H).map(v=>v<<(intervals[i][0]-21)));
 let best=[Infinity,Infinity],out=[];
 for(let shared=0;shared<1<<15;shared++){
  const c=pop(shared);if(c>best[0])continue;
  function search(i,seen,table){if(i===menus.length){
   const z=pop(seen);if(c<best[0]||z<best[1]){best=[c,z];out=[]}
   if(c===best[0]&&z===best[1])out.push([shared,table]);return;}
   for(const x of menus[i]){const a=x&~shared;if(!(a&seen))search(i+1,seen|a,table.concat(a));}
  }search(0,0,[]);
 }
 const inds=x=>Array.from({length:15},(_,j)=>j+21).filter(j=>x>>(j-21)&1);
 return {H,m,best,solutions:out.length,first:out.slice(0,6).map(([s,t])=>[inds(s),t.map(inds)])};
}
const expect = [
 [0,5,[1,2]],[0,6,[0,1]],[7,5,[1,4]],[7,6,[0,2]],
 [8,5,[1,5]],[8,6,[3,4]],[9,5,[1,8]],[9,6,[3,7]],
 [10,5,[1,9]],[10,6,[3,8]],[11,5,[1,9]],[11,6,[3,9]],
 [12,5,[3,7]],[12,6,[3,9]]
];
for(const [H,m,goal] of expect){
 const result=opt(H,m,[0,1,2,3,4]);
 if(String(result.best)!==String(goal))throw Error([H,m,"optimum"]);
 console.log(JSON.stringify(result));
}
```
