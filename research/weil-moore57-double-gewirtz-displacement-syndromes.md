# A binary syndrome distinguishes low and high strips of a double-Gewirtz Moore edge

**Conditional on a degree-57 Moore edge with a Gewirtz mark on both ends.** This is a named partial-chart test, not an existence or nonexistence argument.

[Roth's even seam](https://github.com/eliottcassidy2000/math/blob/5f0aedf7896d031138de2007dd09be6cba924fd9/research/moore57-double-gewirtz-even-seam-and-binary-palette-rank.md) says the doubly marked graph is Eulerian and hence the ten displacement masks in each marked row XOR to zero. Let (K) be the column Gewirtz adjacency matrix, use `F_2`, and compress each strip to its syndrome `Kd`, with `d[a]=K[a,P(a)]` for the row-strip matching permutation (P). It fixes no slots and preserves (K), so [Hardy's exact derangement census](https://github.com/eliottcassidy2000/math/blob/ce48304198740cfda70288e60b19e69bec5e41a6/research/moore57-double-gewirtz-excludes-ranks-55-and-56.md) applies. The three possible weights of (d) are 8, 14 and 20.

The exact enumeration below gives:

| Displacement weight | Distinct masks | Distinct syndromes | Nonzero syndromes of weight 20 / 32 |
|---:|---:|---:|---:|
| 8 | 8715 | 2857 | 336 / 2520 |
| 14 | 2880 | 1 | 0 / 0 |
| 20 | 2100 | 386 | 280 / 105 |

The low and high syndrome sets meet **only at zero**, and the middle masks have zero syndrome. In fact the 14-masks span the full 36-dimensional kernel, and their affine span has dimension 35. All masks together span the full 55-dimensional even-weight space, so a stronger universal linear constraint on an individual strip cannot come just from listing all derangements.

Consequences for any labeled row or, after swapping the marks, column:

* Exactly one nonzero-syndrome strip is forbidden.
* If exactly two strips have nonzero syndrome, they must have the same displacement weight (both 8 or both 20), and their syndromes must agree. In particular, a low and a high nonzero strip cannot cancel each other.
* With one unknown marked strip, the nine known syndromes determine its syndrome. If that is nonzero it determines the strip's displacement *type* (if it is in either set); a vector outside both sets rejects the partial chart immediately. This doesn’t determine labels inside the strip or classify individual Euler circuits.

The mechanism is a [binary seam with retained addresses](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/antipodal-parity-in-crt-blind-trades.md), not an extra scalar overlap congruence. It applies independently of palette rank.

## Exact replay (JavaScript)

Generate the degree-56 group from the [pinned GAP generators](https://github.com/gap-packages/primgrp/blob/6e7eef8e1cc237d47ac43e568af6188455d42ffa/data/gps1.g#L3165), as in the linked census. The unique valency-ten symmetric orbital is the Gewirtz mark. The code below takes its first 560-pair orbital and reproduces the full mask and syndrome census.

```js
const generators = ["(1,2)(4,6)(7,10)(8,12)(9,13)(14,19)(15,21)(16,22)(17,24)(18,25)(20,28)(23,31)(27,34)(29,37)(33,40)(39,45)(41,48)(42,50)(43,51)(44,53)(49,55)","(1,3,5,8,10,15)(2,4,7,11,16,23)(6,9,14,20,29,38)(12,17,22,30,21,25)(13,18,26,33,41,49)(19,27,35,43,52,31)(24,32,39,46,50,55)(28,36,44,53,56,48)(34,42)(37,45,51,40,47,54)"];
const n=56, id=Array.from({length:n},(_,i)=>i);
const gens=generators.map(s=>{
  const p=id.slice();
  for(const m of s.matchAll(/\(([\d,]+)\)/g)){
    const c=m[1].split(",").map(x=>+x-1);
    c.forEach((v,i)=>p[v]=c[(i+1)%c.length]);
  }
  return p;
});
const all=[], seen=new Set();
function add(p){
  const k=String.fromCharCode(...p);
  if(!seen.has(k)){seen.add(k);all.push(p);}
}
add(id);
for(let i=0;i<all.length;i++) for(const g of gens) add(all[i].map(v=>g[v]));
if(all.length!==80640) throw Error("group size");
let mark;
for(let b=1;b<n;b++){
  const orb=new Set(all.map(p=>n*p[0]+p[b]));
  if(orb.size===560){mark=orb;break;}
}
if(!mark) throw Error("missing mark");

function pop(x){let t=0;for(;x;x&=x-1n)t++;return t}
function rank(V){const a=Array(56).fill(0n);for(let x of V)for(let i=55;i>=0&&x;i--)if((x>>BigInt(i))&1n){if(a[i])x^=a[i];else{a[i]=x;break}}return a.filter(Boolean).length}
const rows=id.map(i=>id.reduce((a,j)=>mark.has(n*i+j)?a|(1n<<BigInt(j)):a,0n));
if([...mark].some(e=>!mark.has((e%n)*n+Math.floor(e/n))))throw Error("mark symmetry");
for(let i=0;i<n;i++)for(let j=0;j<n;j++){let c=0;for(let k=0;k<n;k++)c+=Number(mark.has(n*i+k)&&mark.has(n*j+k));if(c!==(i===j?10:mark.has(n*i+j)?0:2))throw Error("mark parameters");}
const masks=new Map([8,14,20].map(k=>[k,new Set()]));
for(const p of all){if(p.some((x,i)=>i===x))continue;let d=0n,k=0;for(let i=0;i<n;i++)if(mark.has(n*i+p[i])){d|=1n<<BigInt(i);k++}if(!masks.has(k))throw Error(k);masks.get(k).add(d);}
function H(v){return rows.reduce((a,r,i)=>pop(v&r)%2?a|(1n<<BigInt(i)):a,0n)}
const images=new Map([...masks].map(([k,S])=>[k,new Set([...S].map(H))]));
const mid=[...masks.get(14)];
if(rank(rows)!==20||rank(mid)!==36||rank(mid.map(x=>x^mid[0]))!==35)throw Error("middle ranks");
if([...new Set([...masks.values()].flatMap(V=>[...V]))].length!==13695||rank([...masks.values()].flatMap(V=>[...V]))!==55)throw Error("total span");
if(images.get(14).size!==1||!images.get(14).has(0n))throw Error("middle syndrome");
const expected=[[8,8715,2857,336,2520],[14,2880,1,0,0],[20,2100,386,280,105]];
for(const [k,m,t,a,b] of expected){const X=images.get(k);if(masks.get(k).size!==m||X.size!==t||!X.has(0n)||[...X].filter(x=>pop(x)===20).length!==a||[...X].filter(x=>pop(x)===32).length!==b)throw Error("census "+k);}
if([...images.get(8)].some(x=>x&&images.get(20).has(x)))throw Error("mixed-type collision");

```
