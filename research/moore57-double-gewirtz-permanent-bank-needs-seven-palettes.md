# A nonconstant permanent bank at a double-Gewirtz edge needs seven palette types

**PROVED (conditional).** Assume both row and column ends of a degree-57 Moore edge grid carry the named Gewirtz actions. Let a bank be a fixed union of column address-pairs, partitioned into whole matching strips by every row star. Group the 56 row stars by their palette on this bank. If the palette varies at all, there are **at least seven distinct types**. Each type is used by at most eight rows, except that **at most one type can be used by 14 rows**. In particular, no type can be used by 9–13 rows. This applies to the whole palette even when a smaller permanent bank is not yet known. It strengthens the [two-palette check](https://github.com/eliottcassidy2000/math/blob/91062b14fabe87f9a8d6d1836d48dae733778de6/research/moore57-two-palette-small-bank-rules-out-rank-72.md) into a quantitative target for the surviving rank-73 case; it does not bound that rank by itself.

## Marked agreement sets force whole classes

Take a class C of row stars with a particular palette on the bank. For two named positions v=(a,b) and w=(c,d) in the same strip of that palette, consider the two row-side permutations given by the column matchings (a,b) and (c,d). The permutations agree at input row i if and only if the two positions lie in the same strip of the row-i palette. Thus if any row separates v,w, the permutations are distinct and the set of agreement rows is a fixed set of a nonidentity element in the 56-point Gewirtz action, containing C.

The [fixed-slot census](https://github.com/eliottcassidy2000/math/blob/ef38c7cd9e3515c7e579eef6b18e3e282c9f36c5/research/moore57-seven-strip-palette-mixing-rank-at-least-72.md) has maximum 14, next largest size 8. The replay below refines the relation among the 120 size-14 fixed sets:
```
intersection size     2      4      6
unordered pairs      3360   2520   1260
```
In particular any class C of size>8 is contained in exactly one such size-14 set F: at least one separating pair of positions exists because the palette varies, and two distinct size-14 sets cannot contain C. For **every** pair of positions lying in one strip of C's palette, either that pair always stays together or its agreement set is F. Every row in F therefore keeps all 56 positions of each original strip together. Since each strip has exactly 56 positions, these are exactly the same named strips, and F=C. Hence a large class is of size 14. Two size-14 classes cannot coexist because all such fixed sets intersect. At most six classes could cover at most 14+5·8=54 rows. Thus seven are required. With exactly seven classes and no size-14 class all seven must have size eight.

This uses actual matching locations and both named group actions. It does not assert that a row permutation belongs to the Gewirtz automorphism group when only one end is marked, or that a proposed bank has a rank-73 completion.

## Exact finite replay for the fixed-set intersection histogram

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
const hist={}, largest=[];
for (const p of all) {
  let bits=0n,k=0;
  for(let i=0;i<n;i++) if(p[i]===i){bits|=1n<<BigInt(i);k++;}
  hist[k]=(hist[k]||0)+1;
  if(k===14)largest.push(bits);
}
if(JSON.stringify(hist)!==JSON.stringify({0:40920,1:16128,2:16520,4:6300,6:336,8:315,14:120,56:1}))throw Error(JSON.stringify(hist));
if(new Set(largest).size!==120)throw Error("marked sets");
for(let i=0;i<largest.length;i++)for(let j=0;j<i;j++)if(!(largest[i]&largest[j]))throw Error("disjoint large fixed sets");

const counts={};for(let i=0;i<largest.length;i++)for(let j=0;j<i;j++){let x=largest[i]&largest[j],n=0;while(x){x&=x-1n;n++;}counts[n]=(counts[n]??0)+1;}console.log(JSON.stringify({counts,max:Math.max(...Object.keys(counts).map(Number))}));
```
