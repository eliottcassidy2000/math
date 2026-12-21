# Modulus seven stops repeated three-symbol exit collisions

For half-gaps in {1,2,3}, a fixed initial residue, a pinned span and a fixed complete left exit register, the largest fiber over **all lengths** is exactly **two** under any finite wheel that includes 3,5,7. This changes [the unbounded doubling clock on wheel 15](https://github.com/eliottcassidy2000/math/blob/e10e219d7b9c0f9d50ca500f1bdfa175302df49f/research/euler-gilbreath-three-symbol-exit-fibers-wheel15.md) to at most one local ambiguity. A colliding pair differs only by (2,1,3) versus (2,3,1) at a single location. This model only asks marked endpoints to pass the wheel.

By Pascal inversion the positions of the even half-gap 2 are fixed, and the odd prefix before the first 2 is fixed. Modulus 3 forces exactly one 1 between successive 2s and at most one after the last 2, with that final tail count fixed by the total span. The beginning and ending residues of each block are therefore fixed, independently of where the unique 1 sits. On wheel 15 only the pre-2 residue 7 and odd block length two permit two placements. Adding 7 leaves only two lifted cases modulo 105:
* Pre-2 residue 82, destination residue 94. A further 2 would land at 98, so this ambiguity can only be terminal.
* Pre-2 residue 97, destination residue 4. The next 2 is legal, but no complete internal block from pre-2 residue 4 reaches another pre-2 residue. In particular no later doubled block is possible.

The finite transition verifier below checks all pre-2 residues modulo 105 and odd block lengths through 7. This is exhaustive because the wheel at 5 permits at most three consecutive half-gaps 3, before and after the unique 1. Every further wheel constraint operates separately inside a block with fixed endpoints, so can only shrink a fiber.

The upper bound remains sharp for arbitrary larger finite wheels: the two 3-letter words (2,1,3) and (2,3,1) have pinned span 6 and register (2,1,1). Their point offsets from the common start have union {0,4,6,10,12}. Modulo 3 and 5 they omit at least one residue; any prime >=7 sees only five points. CRT chooses one start avoiding zero for all these primes at once.

For wheel 105 alone an independent literal census of all 1,727 nonempty tapes (up to the starting residue) finds 51 double fibers, with a double fiber at each length 3 through 18. The longest tape has length 19. On wheel 1155, there are 5,737 tapes, 77 double fibers and maximum length 18. Counts across distinct starting residues are separate fibers. The finite enumeration is legitimate because the 105-wheel has the gap 199→209 with no wheel survivor on the intervening odd sites, so a tape capped at physical gap 6 cannot traverse a complete period.

## Exact transition and literal replay

```js
const W=105,ok=x=>x%3&&x%5&&x%7,V=Array.from({length:W},(_,x)=>x).filter(x=>ok(x)&&ok(x+4)),L=[];
for(const a of V)for(let l=1;l<=7;l++){let c=0;for(let j=0;j<l;j++){let v=a+4,good=true;for(let i=0;i<l;i++){v+=i===j?2:6;if(!ok(v)){good=false;break}}if(good)c++;}
 if(c){let v=(a+6*l)%W;L.push({a,l,c,v,next:V.includes(v)});}
}
let D=L.filter(x=>x.c>1),reach=[];
for(let d of D.filter(q=>q.next)){const seen=new Set([d.v]),work=[d.v];for(let x of work)for(let e of L.filter(z=>z.a===x&&z.next))if(!seen.has(e.v)){seen.add(e.v);work.push(e.v);}
reach.push([d.a,d.v,work]);}
if(JSON.stringify(D)!=='[{"a":82,"l":2,"c":2,"v":94,"next":false},{"a":97,"l":2,"c":2,"v":4,"next":true}]'||JSON.stringify(reach)!=="[[97,4,[4]]]")throw Error("transitions");
function census(W){
const g=(a,b)=>b?g(b,a%b):a,ok=r=>g(r,W)===1;
function L(w){let a=w.slice(),v=[];while(a.length){v.push(a[0]);a=a.slice(1).map((x,i)=>Math.abs(x-a[i]));}return v.join(",")}
let cnt=0,maxlen=0,fibers=[],max=0,counts=[];
for(let r=0;r<W;r++)if(ok(r)){let M=new Map,w=[];
 function walk(z){
  if(z-r>2*W)throw Error("barrier failure");
  if(w.length){let k=(z-r)+"|"+L(w),v=M.get(k)||[];v.push(w.slice());M.set(k,v);cnt++;maxlen=Math.max(maxlen,w.length);}
  for(let x=1;x<=3;x++)if(ok(z+2*x)){w.push(x);walk(z+2*x);w.pop();}
 }
 walk(r);
 for(let v of M.values()){
  max=Math.max(max,v.length);if(v.length!==2)continue;
  let [u,w]=v,d=u.map((x,i)=>x!==w[i]?i:-1).filter(i=>i>=0);
  if(d.length!==2||d[1]!==d[0]+1||u[d[0]-1]!==2||u[d[0]]+u[d[1]]!==4||u[d[0]]===2)throw Error("swap");
  counts[u.length]=(counts[u.length]||0)+1;fibers.push([r,v]);
 }
}
return {cnt,maxlen,max,double:fibers.length,counts,witness:fibers.find(([r,w])=>w[0].length===3)};
}
let a=census(105),b=census(1155);
if([a.cnt,a.maxlen,a.max,a.double,b.cnt,b.maxlen,b.max,b.double].join()!=="1727,19,2,51,5737,18,2,77")throw Error("census");
```
