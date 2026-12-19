# Three common reads before phase disclosure, but not four

In the [cap-twelve wheel](https://github.com/eliottcassidy2000/math/blob/5ef984bf3e46ff9e57f0cc29664651f7bf24a835/research/euler-cap-twelve-wheel-sharp-admissible-164-gaps.md), there are 32 normalized 165-point shapes. The [prepared-pool work](https://github.com/eliottcassidy2000/math/blob/647642566bf9dde3a42285940996584665c90ec7/research/euler-cap-twelve-shared-first-read-extension.md) asked for a common first query before knowing whether the starting phase will be supplied. Now delay the phase decision for an entire initial part of the tree. Before disclosure the strategy sees only physical answers. After disclosure it must finish in at most five total reads if phase is supplied, or six if it is withheld.

**Three reads can be shared, and four cannot, even with all 165 sites available.** The following twelve-site pool suffices for three:

    12, 23, 31, 52, 62, 90, 86, 107, 129, 132, 149, 158

First read 90 and 86. Third read 129 when those answers differ, and 52 when they agree. Then take the appropriate continuations. The earlier displayed thirteen-site common-first pool (the installed ten plus 0,17,60) cannot share even its second read at the two deadlines. The exact minimum prepared pool for this three-read delay is twelve, as shown below.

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

## Twelve sites are also necessary

Every three-read prefix passing the all-site continuation checks uses the four cut classes of 90, 86, 129 and 52. More precisely, the first pair can be in either order; the third cut is that of 129 when their physical answers differ and 52 when they agree. This statement about route labels uses the named representative sites; for complementary representatives one simply swaps the corresponding answer names.

The [previous known-phase lower-bound replay](https://github.com/eliottcassidy2000/math/blob/df296eff93ce6a029fbe012f1a435c4bd854eea9/research/gilbreath-cap-twelve-optimal-fast-noiseless-prepared-pools.md) exhibits nine disjoint supports of pairwise shape differences. Each must be hit. The four prefix cuts hit only two of these supports: 90 and 86 both hit the same support, 129 hits one more, and 52 hits none. An eleven-site pool has just one site for each of the remaining seven supports. Merge equal or complementary columns in each. This leaves exactly 2·2·2·4·10·2·4 = 2,560 cut banks. None passes the three-read test.

Append to the replay above:

```js
const D0=[[30,31,32],[132,133,134],[6,8,11,12],[15,16,17,18,19,20,21,22,23,24,25,26],[37,39,43,46,48,49,51,54,55,56,57,59,60,61,62,64,65,68,69],[70,71,73,74,76,78,79,81,82,84,86,87,88,90,93,95,97],[152,153,156,158],[138,139,140,141,142,143,144,145,146,147,148,149],[100,103,105,107,108,110,111,112,114,115,116,119,121,122,124,125,126,128,129]];
const forced=[90,86,129,52], classes=new Set(forced.map(j=>norm(V[j])));
const Q=[...new Map(all.map(j=>[norm(V[j]),j])).values()];
function split(mask){
 const memo=new Map();
 return function f(s){
  const n=pc(s);
  if(n<=1)return true;if(memo.has(s))return memo.get(s);
  const t=Q.some(j=>{const a=s&(V[j]^mask);return 2*pc(a)===n&&f(a)&&f(s^a);});
  memo.set(s,t);return t;
 };
}
const easy=split(0),prefix=[];
for(const p of Q){
 const m=V[p];if(pc(m)!==16||!easy(m)||!easy(~m))continue;
 const hard=split(m);if(!hard(-1))continue;
 function moves(a,b){
  const n=pc(a),out=[];
  for(const j of Q){
   const aa=a&(V[j]^m),bb=b&(V[j]^m),cc=a^aa,dd=b^bb;
   if(2*pc(aa)!==n||2*pc(bb)!==n)continue;
   if(easy(aa)&&easy(bb)&&easy(cc)&&easy(dd)&&hard(aa|bb)&&hard(cc|dd))
    out.push([j,aa,bb,cc,dd]);
  }
  return out;
 }
 for(const [q,a,b,c,d] of moves(m,~m)){
  const l=moves(a,b),r=moves(c,d);
  for(const [j] of l)for(const [k] of r)prefix.push([p,q,j,k]);
 }
}
const sig=prefix.map(w=>String(w.map(j=>norm(V[j])))).sort();
const should=[[90,86,129,52],[86,90,129,52]].map(w=>String(w.map(j=>norm(V[j])))).sort();
if(String(sig)!==String(should))throw Error("prefix list");
const supports=new Set();
for(let i=0;i<32;i++)for(let j=0;j<i;j++)
 supports.add(String(V.flatMap((v,k)=>((v>>i)^(v>>j))&1?[k]:[])));
if(new Set(D0.flat()).size!==D0.flat().length||D0.some(d=>!supports.has(String(d))))
 throw Error("not disjoint necessary domains");
const D=D0.filter(g=>g.every(j=>!classes.has(norm(V[j]))))
          .map(g=>[...new Map(g.map(j=>[norm(V[j]),j])).values()]);
let count=0;
function banks(k,B){
 if(k===D.length){count++;if(search(B,3).length)throw Error("eleven-site pool");return;}
 for(const j of D[k])banks(k+1,[...B,j]);
}
banks(0,forced);
if(D.length!==7||count!==2560)throw Error("pool census");
```

## Known physical erasures: 24 sites are necessary and sufficient for one

Suppose the unavailable site is known before the audit starts. Both exact deadlines and the three-read delay must still hold. The minimum robust installed pool is **24 physical sites** for one erasure, and even all 165 sites cannot tolerate arbitrary two erasures.

For the lower bound there are twelve disjoint physically marked sets, each necessary: the four forced cut classes, the seven disjoint difference supports not hit by them, and the remaining sites. The last claim needs a separate check: giving the decoder every site in the first eleven sets still fails the three-read test. Thus each of the twelve sets must contain at least two installed sites, or an erasure can remove it entirely. The class of site 86 consists of just 78 and 86, so two erasures can always kill a mandatory class.

For an upper bound choose two equivalent physical sites in each class of the following successful minimum cut bank: 90,86,129,52,31,134,11,25,65,156,147,104. One choice of pairs is
```
(74,76), (78,86), (112,114), (35,40),
(30,31), (133,134), (6,11), (15,16),
(60,65), (152,156), (138,143), (99,104).
```
After a named erasure every class still has an available representative. Complementing a representative only swaps the physical answer labels; it does not alter either deadline. This is a failed-site tolerance result, not a claim that an unannounced erased query costs nothing in the read count.

Append:
```js
const WIT=[74,76,78,86,112,114,35,40,30,31,133,134,6,11,15,16,60,65,152,156,138,143,99,104];
const first11=all.filter(j=>classes.has(norm(V[j]))||D0.some(g=>
  g.every(k=>!classes.has(norm(V[k])))&&g.includes(j)));
if(search(first11,3).length||String(all.filter(j=>norm(V[j])===norm(V[86])))!=="78,86")
 throw Error("erasure lower bound");
if(new Set(WIT).size!==24||WIT.some(j=>!search(WIT.filter(k=>k!==j),3).length))
 throw Error("erasure witness");
```
The [minimum-bank census](https://github.com/eliottcassidy2000/math/blob/f6a44f92ce3c3aa0643e32037534c9c9d55ef8fa/research/gilbreath-three-read-delay-all-minimum-banks.md) counts cut banks and physical realizations separately. Here that distinction decides robustness: two equivalent cuts at different sites add no noiseless information, yet they are exactly what is needed at the doubly represented mandatory class.
