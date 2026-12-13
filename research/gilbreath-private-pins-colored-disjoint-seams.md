# Color the private reads, not the whole Gilbreath dependency hull

The [disjoint full-cone obstruction](https://github.com/eliottcassidy2000/abstract-structures/commit/d0657bd0468eef6aa6adca9496fdc5f74d9390fb) rules out the literal triangles even where all the individual orange cells obey the proposed slope. The [actual winner forest](https://github.com/eliottcassidy2000/math/commit/727671182a41e72afeacbe570b2cc897fadf676f) retains a real shared source rather than paying twice for it. Here is a distinct repair: overlap is permitted in the *public colors*, but exact corrections must have disjoint owners. This is a certificate model, not a claim that the original full triangles can be packed.

## Public colors and private pins

In a cone, assume a validated top-row cap M, and publish the residues modulo m of its positive half-gaps. A private pin reveals the exact half-gap at one top index. A cone accepts its certificate when every completion within the cap, consistent with the public colors and pins, and admissible as a prime tuple, has apex at least 2. Admissible here means there is a missing starting residue at each prime in the finite offset pattern; no assumption that the completion occurs as consecutive primes. For k gaps a prime greater than k+1 is automatic. An invalid completion produces exactly the set of positions where it differs from the actual row. Hence the private pin sets are exactly the hitting sets of these difference sets. Their minimal members are a finite menu for each cone.

For infinitely many cones, disjoint private ownership exists **iff every finite family can choose disjoint certificates**. Necessity is immediate; sufficiency follows by taking the finitely branching tree of choices for the first n cones and applying Koenig's infinity lemma. Local clearance requirements on each candidate certificate may prune its menu before applying the same equivalence. In the special regime of empty certificates and singleton choices, Hall's finite condition on all finite families of nontrivial cones is therefore exact. This is the same use of a marked Hall condition as a [knight board seam](https://github.com/eliottcassidy2000/math/commit/9f5abf3a3b675219e5303b478c4c017ce6c26b77), but the matching is between cones and exact read positions, not between full triangles. Neither compactness nor a finite example establishes Hall's condition for all actual primes.

## The four consecutive-prime cones in and beside the picture

Use top half-gap index 0 for 3 to 5. Let A=[21,28], B=[22,29], C=[24,32], D=[31,35]. Their starting rows are respectively
```
3 4 2 1 2 1 2 7      cap 7, apex 2
4 2 1 2 1 2 7 2      cap 7, apex 3
1 2 1 2 7 2 3 1 5    cap 7, apex 2
1 5 1 3 3            cap 5, apex 2
```
The caps are supplied public information. Testing prime admissibility costs just moduli 3,5,7 (mod 2 passes automatically). The minimum **total exact pins subject to disjointness** is:
```
m    2      3      4       5      6      7
     none   none   5       5      1      0
```
For mod 3, both A and B individually require pin 27: each has a binary, wheel-admissible completion changing only that position. The obstruction is not an arbitrary tie in choosing certificates. Mod 6 adds precisely parity to the mod-3 colors. There are then no binary admissible completions for A,B,D; for C exactly two survive, changing index 24 alone or indices 24 and 31. Fixing the value 1 at 24 certifies C, and all four can now use disjoint pin sets. Over the admissible completions that remain the four apices equal their actual values, not merely their orange indicators. The public color alone does not claim to know the winner source: A and C have the *same* source 28 and toll 5, yet the private correction is needed only by C.

The odds/evens distinction is material: increasing m is not a monotone refinement unless there is divisibility. Parity alone and mod 3 alone both fail on the four cones; their join passes with one private exact pin. Mod 5, an odd-modulus alternative, already permits disjoint sets {26}, {25,27}, {24,28}, and the empty set. This is not geometric clearance of the original tips; two tips already lie on the triple-slope line itself.

**Include the fourth clique member.** [Gauss's sheet calculation](https://github.com/eliottcassidy2000/math/commit/57483984ab3f77bdbb854ba3b85b305bc4a81df8) adds the cell (23,7), whose top word is (2,1,2,1,2,7,2,3), cap 7 and apex 4. With this cell and the preceding four, the costs for m=2,3,4,5,6,7 are respectively impossible, impossible, 7, impossible, 1, 0. In particular the one exact mod-six pin at 24 still works; the cheap mod-five scheme for four cells no longer extends. This is a strict distinction between the arithmetic read and the number of necessary physical sheets.

## Square-sum and knight coordinates carry different seam data

A and C have tip displacement (3,1) in (x,t). Subtract the unit-slope coordinate: (x,t)->(x−t,t), so the displacement is the legal knight step (2,1). Adding the square-sum reflection x->25−x instead gives the signed knight step (−2,1) in (25−x+t,t). This labels the two ports but does not assert that knight steps in general preserve a winner.

The reflection pair 25−x,36−x sends x=21 to ports (4,15), and x=24 to (1,12): the port separation 11 is invariant under the translation, with each port moving by −3. In the actual square-sum graphs, [the old N=15 path](https://github.com/eliottcassidy2000/math/commit/cdd1d59640afc802a0ba9ae0ab3351b04564ea4f) has end ports 8,9. N=16 attaches to 9 by sum 25; N=17 attaches to 8 by the same reflection. These two extensions keep every old path edge. N=23 has three unoriented paths; the closest to the unique N=17 path retains 11 of its 16 edges, so five old edges really must be replaced. The new vertex 23 itself has ports 2 and 13 (sums 25 and 36), but the number of replaced old edges is a *global* seam price, not a number supplied by its degree. This is an independent finite comparison of marked versus physical reuse, not a transfer of Hamiltonicity to prime gaps.

## A finite obstruction to disjoint pins even after merging shared winners

The modulo-six repair for the four marked cones is not a universal solution, even far from the slope boundary. In the same actual prime tape take the depth-two cones [58,60] and [60,62]. Their half-gap rows are (1,5,7) and (7,2,1), both capped by 7. Their apices are 2 and 4, and following the strictly larger parent gives **different** owners, top sites 59 and 60 respectively. Change only their common top entry 60 from 7 to 1. Both completions retain every mod-six color; the apex becomes zero in either. The offset sets of the altered cones are {0,2,12,14} and {0,2,6,8}; modulo three both omit one, modulo two they omit one, and larger primes cannot be covered by four offsets. Thus each cone necessarily pins site 60. They cannot choose disjoint private pins, even if sharing within a single owner is allowed.

This obstruction has an *exact repair* in the read model: publish a single extra bit at site 60, distinguishing 1 from 7 (equivalently its bit of weight 2). Conditioned on the cap and residue those are the only options; revealing the bit removes the only shared top address from the private menus. The remaining sites for the two cones are disjoint, so enough private pins are then available. The common-bit cost for this pair is exactly one. Thus the meaningful infinite object is not just the colored owner forest: it also has a set of promoted public seam bits. With the public bits chosen, the compactness/Hall test applies to the residual exact-pin menus. This is a new constraint even away from the outer boundary; it does not give a uniform bound on promoted bits or prove global prime confinement.

To replay, the half-gap generator below gives `g.slice(58,63)=[1,5,7,2,1]`; apply `apex` to its two original and two changed length-three slices.

## Exact replay (JavaScript)

```js
let ps=[];
for(let p=2;p<=500;p++)if(ps.every(q=>q*q>p||p%q))ps.push(p);
const g=ps.slice(1,-1).map((p,i)=>(ps[i+2]-p)/2);
const intervals=[[21,28],[22,29],[24,32],[31,35]];
const top=intervals.map(([a,b])=>g.slice(a,b+1));
function apex(a){
  while(a.length>1)a=a.slice(1).map((v,i)=>Math.abs(v-a[i]));
  return a[0];
}
function menu(a,m){
  const cap=Math.max(...a), bad=new Set();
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
function pop(x){let n=0;for(;x;x&=x-1)n++;return n;}
function best(m){
  const choices=top.map(a=>menu(a,m));let val=Infinity;
  function pick(i,used){
    if(i===choices.length){val=Math.min(val,pop(used));return;}
    for(const x of choices[i]){
      const y=x<<(intervals[i][0]-21);
      if(!(used&y))pick(i+1,used|y);
    }
  }
  pick(0,0);return val;
}
if([2,3,4,5,6,7].map(best).join()!=="Infinity,Infinity,5,5,1,0")throw Error("pin table");
intervals.splice(2,0,[23,30]); top.splice(2,0,g.slice(23,31));
if([2,3,4,5,6,7].map(best).join()!=="Infinity,Infinity,7,Infinity,1,0")throw Error("five-cell pin table");
if(g.slice(58,63).join()!=="1,5,7,2,1")throw Error("cross-owner input");
if([g.slice(58,61),g.slice(60,63),[1,5,1],[1,2,1]].map(apex).join()!=="2,4,0,0")throw Error("cross-owner seam");
function paths(n){
  const adj=Array.from({length:n+1},(_,u)=>Array.from({length:n},(_,i)=>i+1)
    .filter(v=>u!==v&&Number.isInteger(Math.sqrt(u+v))));
  const out=[];
  function visit(a,mask){
    if(a.length===n){if(a[0]<a.at(-1))out.push(a);return;}
    for(const v of adj[a.at(-1)])if(!(mask&(1<<v)))visit(a.concat(v),mask|(1<<v));
  }
  for(let v=1;v<=n;v++)visit([v],1<<v);
  return out;
}
const edge=(a,b)=>Math.min(a,b)+","+Math.max(a,b);
const edges=p=>p.slice(1).map((b,i)=>edge(p[i],b));
const p=[15,16,17,23].map(paths);
if(p.map(x=>x.length).join()!=="1,1,1,3")throw Error("square-sum counts");
const old=edges(p[2][0]);
const min=Math.min(...p[3].map(q=>{const e=new Set(edges(q));return old.filter(x=>!e.has(x)).length;}));
if(min!==5)throw Error("square-sum seam");
```
