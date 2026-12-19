# Four span symbols are optimal with a wrong sign and a fresh lie

At width seven, use half-gaps 1–7, at most two above 4, true top parity and a **trusted tag depending only on compressed span S=Σ floor(gap/2)**, where gap denotes the half-gap. Allow one wrong ternary comparison sign and, separately, one wrong fresh second-bit answer. The task is the first positive depth with left height greater than 1, or never.

**Exactly four tag symbols suffice, with exactly three transcript-selected fresh reads, even chosen simultaneously.** Both minima are sharp on actual consecutive primes. No three-symbol tag on S can work even with the entire second-bit plane and feedback. This improves the [five-symbol mod-5 solution](./gilbreath-wrong-sign-span-mod5-mod7-fresh-faults.md) in alphabet size rather than insisting on a modulus. It is not the pooled-one-lie problem.

## Upper certificate

On compressed span S=5,6,...,13, use respectively the tags
```
1 0 2 3 1 0 3 2 1
```
and tag 0 elsewhere. The capped wheel has 10,146 words (test residues 3,5,7 on their eight offsets). Form every exact and one-deviation report from the full direction log, grouping by parity and this new tag. For each report with two or more labels intersect the second-bit difference masks of all unlike-label pairs. The replay verifies that there are 454 such reports and the intersection always has at least three cells. Choose any three of them; different labels then differ at every one of those three answers, so their radius-one error balls are disjoint. This intersection test explicitly proves a simultaneous bank exists, not just a minimum pairwise distance.

## Lower certificates

Two direction logs can share a one-deviation report precisely when their distance is at most two. If their entire second-bit planes likewise differ in at most two places, any protocol has a common fresh-answer transcript using at most one error relative to each world: assign the differing sites between the two lie budgets. This remains valid even with feedback. The actual witness pairs below form a K4 on spans {6,7,8,9} with those properties. So each span needs a different tag no matter how many fresh second bits can be read.

The actual equal-span pair with starts 1,155,929 and 21,957,961, used in [Gauss's three-read lower bound](./gilbreath-wrong-sign-span-mod5-mod7-fresh-faults.md), still forces three fresh reads for **any** span tag. Under a common noisy sign report, any at-most-two reads can be answered with one lie on either candidate, while their labels differ.

## Exact replay

```js
function scan(C){
const cand=new Map();
function go(w,c,off){
 if(w.length===7){cand.set(w.join(),null);return}
 for(let i=1;i<=7;i++){if(c+(i>4)>2)continue;const o=[...off,off.at(-1)+2*i];if([3,5,7].some(p=>o.length>=p&&new Set(o.map(x=>x%p)).size===p))continue;go([...w,i],c+(i>4),o);}
}
go([],0,[0]);
const bank=new Map();let mx=0,ex=null;
for(const [str,p] of cand){const w=str.split(",").map(Number), S=w.reduce((a,x)=>a+(x>>1),0), t=C[S]??0, key=w.map(x=>x&1).join("")+t+":";
let a=w,dir="",L=[],bits=[];while(a.length){L.push(a[0]);bits.push(...a.map(x=>x>>1&1));const d=a.slice(1).map((x,i)=>x-a[i]);dir+=d.map(x=>1+Math.sign(x)).join("");a=d.map(Math.abs);}
const hot=L.findIndex((x,i)=>i>0&&x>1);
const ds=[dir];for(let i=0;i<dir.length;i++)for(const c of "012")if(dir[i]!==c)ds.push(dir.slice(0,i)+c+dir.slice(i+1));
for(const d of ds){const k=key+d;if(!bank.has(k))bank.set(k,[]);let ar=bank.get(k);ar.push({w,p,hot,dir,bits});const z=new Set(ar.map(e=>e.hot)).size;if(z>mx){mx=z;ex=[k,ar];}}
}

let n=0,bad=[],maxPairs=0;for(const [k,ar] of bank){const P=[];for(let i=0;i<ar.length;i++)for(let j=i+1;j<ar.length;j++)if(ar[i].hot!==ar[j].hot){let M=0;for(let s=0;s<28;s++)if(ar[i].bits[s]!==ar[j].bits[s])M|=1<<s;P.push(M);}
if(!P.length)continue;n++;if(P.reduce((a,b)=>a&b,-1).toString(2).replace(/0/g,"").length<3)bad.push([k,ar.map(e=>[e.w,e.hot]),P]);
}return [n,bad.length,bad.slice(0,2)];}
const C4={5:1,6:0,7:2,8:3,9:1,10:0,11:3,12:2,13:1};
if(scan(C4).join()!=="454,0,")throw scan(C4);
const P=n=>{if(n<2)return false;for(let i=2;i*i<=n;i++)if(n%i===0)return false;return true};
function audit(start,w){
 let p=start;if(!P(p))throw p;
 for(const g of w){for(let j=1;j<2*g;j++)if(P(p+j))throw [p,j];p+=2*g;if(!P(p))throw p;}
 let a=w,d="",bits=[],hit=-1;
 while(a.length){const j=7-a.length;if(j&&hit<0&&a[0]>1)hit=j;bits.push(...a.map(x=>x>>1&1));const b=a.slice(1).map((x,i)=>x-a[i]);d+=b.map(x=>1+Math.sign(x)).join("");a=b.map(Math.abs);}
 return {d,bits,hit,S:w.reduce((s,x)=>s+(x>>1),0),par:w.map(x=>x&1).join("")};
}
const W=[[2671,3887549,[3,3,2,1,2,3,4],[1,3,2,1,2,3,4]],[27791,274831,[1,3,2,3,4,3,2],[3,3,2,3,4,3,2]],[36887,267643,[6,1,6,3,2,3,1],[2,1,6,3,2,3,1]],[95701,1570871,[3,3,2,3,4,3,5],[1,3,2,3,4,3,5]],[135589,350411,[2,3,1,3,3,2,3],[6,3,1,3,3,2,3]],[5045057,20725451,[1,2,4,3,2,1,2],[3,6,4,3,2,1,2]]];
const E=new Set();for(const [p,q,u,v] of W){const a=audit(p,u),b=audit(q,v);if(a.par!==b.par||a.hit===b.hit||[...a.d].filter((x,i)=>x!==b.d[i]).length>2||a.bits.filter((x,i)=>x!==b.bits[i]).length>2)throw [p,q];E.add([a.S,b.S].sort().join());}
if([...E].sort().join("|")!=="6,7|6,8|6,9|7,8|7,9|8,9")throw E;
const a=audit(1155929,[4,3,5,4,3,2,3]),b=audit(21957961,[6,3,5,4,3,2,1]);
if(a.S!==b.S||a.par!==b.par||a.hit===b.hit||[...a.d].filter((x,i)=>x!==b.d[i]).length>2)throw [a,b];
```

The [corrected trit truthful-fresh result](./gilbreath-corrected-trit-one-wrong-sign-fixed-five-actual.md) allows three tag symbols at a different fault budget. The [pinned two-residue problem](./gilbreath-pinned-noisy-span-exact-residue-budget.md) instead puts the error on the span reads. The [palindrome pruning threshold](./chord-palindrome-pruning-polynomial-fixed-scale.md) provides a useful contrast: deleting ordered addresses is an interval problem, while a shared tag here is coloring an actual prime conflict graph. None of these translated models proves the prime-2 wall.
