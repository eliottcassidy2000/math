# Seven-site spectral deletion deck: exact finite recovery threshold and two counterexamples

25 December 2026. Follow-up to the [seven-site marked spectral collision](https://github.com/eliottcassidy2000/math/commit/148e61412eb030a63f4add01d906b5677d08a657) and [peer's integral rotation certificate](https://github.com/eliottcassidy2000/each-problem/commit/ad2b5771a86f89feab1880a38ae9334b6b6390eb).

Let D_A(T) be the unordered multiset of ordinary adjacency characteristic polynomials of the seven vertex-deletion cards of T. Let D_B similarly use skew adjacency. The following statements are finite exact results for order seven, not general reconstruction theorems.

1. **D_A plus parent ordinary spectrum plus parent score multiset determines H.** This applies to all order-seven tournaments, including nonstrong ones. The lower two ingredients separately fail, even for strong boards.
2. D_A plus parent ordinary spectrum has 245 distinct signatures across the complete order-seven board census; two signatures contain unequal H. Adding score multiset gives 388 signatures and zero unequal-H signatures. D_A plus score multiset gives 387 signatures with one unequal-H signature.
3. Restrict to strong boards and use the full parent bank (both spectra, marked all-one skew resolvent, scores). D_B still leaves 36 conflicting signatures (245 total). D_A resolves every conflict (297 signatures), so the ordinary rather than skew card spectra matter here. The weaker parent ordinary spectrum and scores already suffice to resolve D_A, as in item 1. 

## Two sharp missing-coordinate witnesses

**Omit scores.** Pair masks 147984 and 542224, with outgoing rows [32,33,67,71,15,28,51] and [32,97,67,7,79,28,41], have H=81,83. Both parent spectra and marked all-one resolvent agree. Their common ordinary polynomial is z^7−10z^4−17z^3−18z^2−10z−2; their common skew polynomial is z^7+21z^5+83z^3+23z. Their marked even moments for k=0,2,4,6 are 7,−32,352,−4896. The common D_A consists of the four coefficient tuples below, where a tuple (a,b,c,d) encodes z^6−a z^3−b z^2−c z−d:
    (7,9,7,2) twice; (6,7,6,2) twice;
    (6,9,5,1) twice; (2,1,0,0) once.
But their respective score multisets are (1,2,3,3,4,4,4) and (1,3,3,3,3,3,5). Thus even the entire ordinary spectral deletion deck plus BOTH complete parent spectra and the marked resolvent can miss H mod4.

**Omit parent polynomial.** Pair masks 139568 and 1188144, outgoing rows [96,17,35,71,13,26,54] and [96,17,35,71,13,90,22], have H=143,141 and common scores (2,2,3,3,3,4,4). The common D_A:
    (6,6,6,1) once; (8,10,11,4) twice;
    (7,8,9,3) twice; (6,6,7,2) twice.
Their parent polynomials differ only in constant coefficient, −12 versus −11. This is precisely the integration constant lost when the sum of deletion characteristic polynomials gives the parent's derivative.

## Complete finite verification

Generate all ordinary representatives up to six by extending each previous representative over all new-vertex contact masks and marking its whole relabeling orbit. Enumerate all 3584 extensions of the 56 representatives at size six; every seven-vertex class occurs because deletion supplies a size-six representative. Duplicates do not affect the grouping statements. All computations use exact integer traces for k≤7 (bounded far below 2^53); Newton identities identify the characteristic polynomial from the power traces.

~~~js
const perms=a=>a.length?a.flatMap((x,i)=>perms(a.filter((_,j)=>i!==j)).map(p=>[x,...p])):[[]];
function mask(q,p){let k=0,m=0;for(let i=0;i<p.length;i++)for(let j=i+1;j<p.length;j++,k++)if(q[p[i]]>>p[j]&1)m|=1<<k;return m}
function ext(q,s){let n=q.length;return q.map((v,i)=>v|((s>>i&1)<<n)).concat(((1<<n)-1)^s)}
let reps=[[0]];
for(let n=2;n<=6;n++){
 const p=perms([...Array(n).keys()]),seen=new Set(),next=[];
 for(const q of reps)for(let s=0;s<1<<(n-1);s++){
  const x=ext(q,s);if(seen.has(mask(x,p[0])))continue;
  next.push(x);for(const v of p)seen.add(mask(x,v));
 }
 reps=next;
}
if(reps.length!==56)throw Error('census');
function del(q,v){const p=q.map((_,i)=>i).filter(i=>i!==v);return p.map(i=>p.reduce((s,j,k)=>s|((q[i]>>j&1)<<k),0))}
function pow(q,sk){let n=q.length,A=q.map((v,i)=>q.map((_,j)=>i===j?0:(v>>j&1)?1:sk?-1:0)),U=A.map((_,i)=>A.map((_,j)=>+(i===j))),tr=[],ms=[];
 for(let k=1;k<=n;k++){U=U.map(row=>row.map((_,j)=>row.reduce((s,w,l)=>s+w*A[l][j],0)));tr.push(U.reduce((s,r,i)=>s+r[i],0));ms.push(U.flat().reduce((s,x)=>s+x,0));}return {tr,ms}
}
function ham(q){let n=q.length,d=Array.from({length:1<<n},()=>new Int32Array(n));for(let i=0;i<n;i++)d[1<<i][i]=1;
 for(let s=1;s<1<<n;s++)for(let i=0;i<n;i++)if(d[s][i])for(let t=q[i]&~s;t;t&=t-1){let b=t&-t;d[s|b][31-Math.clz32(b)]+=d[s][i]}
 return d[(1<<n)-1].reduce((a,b)=>a+b,0)
}
function strong(q){let n=q.length;for(let v=0;v<n;v++){let s=1<<v,t=s;while(t){let b=t&-t;t^=b;let i=31-Math.clz32(b),a=q[i]&~s;s|=a;t|=a}if(s!==(1<<n)-1)return false}return true}
const maps=Array.from({length:5},()=>new Map()),bad=maps.map(()=>new Set()),mem=new Map();
function record(j,k,h){if(maps[j].has(k)&&maps[j].get(k)!==h)bad[j].add(k);else maps[j].set(k,h)}
for(const q0 of reps)for(let s=0;s<64;s++){
 const q=ext(q0,s),h=ham(q),deg=q.map(v=>v.toString(2).replace(/0/g,'').length).sort((a,b)=>a-b).join(),a=pow(q,false).tr,b=pow(q,true);
 const cards=q.map((_,i)=>{const c=del(q,i),k=c.join();if(!mem.has(k))mem.set(k,[pow(c,false).tr,pow(c,true).tr]);return mem.get(k)});
 const da=cards.map(x=>x[0].join()).sort().join(';'),db=cards.map(x=>x[1].join()).sort().join(';');
 record(0,da+'|'+deg,h);record(1,da+'|'+a.join(),h);record(2,da+'|'+a.join()+'|'+deg,h);
 if(strong(q)){let k=JSON.stringify([a,b.tr,b.ms,deg]);record(3,k+'|'+da,h);record(4,k+'|'+db,h)}
}
const actual=[maps.map(x=>x.size),bad.map(x=>x.size)];
if(JSON.stringify(actual)!==JSON.stringify([[387,245,388,297,245],[1,2,0,0,36]]))throw Error(JSON.stringify(actual));
~~~

## Structural bridge

The [marked root observer](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/rooted-cycle-observations/README.md) distinguishes a global trace-resolvent from physical local probes. The [deletion singular-value result](https://github.com/eliottcassidy2000/each-problem/commit/617a8ffb4aec59e90d663088c4baaa538aed5e13) distinguishes support size from eigenclock. Here the finite order-seven deck alone loses an integration constant and score assignment; a modest triple register recovers H exactly in this finite case. Higher-order failure/sufficiency remains open.
