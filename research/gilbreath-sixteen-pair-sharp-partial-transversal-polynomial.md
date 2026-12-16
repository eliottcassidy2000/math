# The sixteen-pair wheel plateau, at every partial-transversal size

The [exact complete-transversal count](https://github.com/eliottcassidy2000/math/blob/4efb344724b70d834ae172d3786a0775b7ddd756/research/gilbreath-matching-transversal-exact-survival-plateau.md) gives 1,536 survivors when choosing one endpoint from each of 16 forbidden pairs. The same original width-eight, two-block, full-only setup admits a coefficientwise sharp count for all partial selections (choose zero or one endpoint per pair). **One named bank attains the entire polynomial**. It leaves 12,549,978 surviving choices of all sizes, including 4,422 of the 4,480 choices of size three. Those missing 58 triples are already unavoidable at saturation, whether or not a bank maximizes complete survivors.

On each prime let its polynomial count the locally admissible choices by size. The same partition-of-pairs argument as in the source gives a coefficientwise upper bound by the product of the polynomials on a selection of witnessing primes. At 16 pairs their source-proved capacities force the unique size assignment (1,2,7,4,2) on (11,13,17,19,23). Enumeration gives simultaneous coordinatewise maxima of the local polynomials:
```
prime 11: 1 2
prime 13: 1 4 4
prime 17: 1 14 84 231 271 168 56 8
prime 19: 1 8 24 23 6
prime 23: 1 4 4
```
Their product has coefficients
```
1 32 480 4422 27723 124398 410465 1010197 1865912
2587924 2684232 2064240 1159584 463296 125056 20480 1536
```
To attain them use the local maxima below, put silent full steps at other designated primes, and apply the literal CRT assembly and rescaling from the source. The local survivor polynomials then multiply with equality, not just for the top coefficient. For this particular bank the extra minimal forbidden sets are 58 triples and 42 quadruples: local counts add because the wheel groups use disjoint pairs and the other optional branches are silent. This is not a claim that 42 is a universal lower bound for additional quadruples.

The enumeration takes every prefix ratio c mod p and every induced matching in the resulting graph. The matching filter requires disjoint endpoints and forbids all cross-pair conflicts. A partial choice is extended by skipping the next pair or choosing either endpoint; its omission mask is intersected on each selection. A failing set is minimal exactly when removing any one selected endpoint restores a nonempty mask. Early stopping on empty masks loses no minimal failures.

```js
function row(p,k) {
 const md=(x)=>(x%p+p)%p,U=2**p-1, records=new Map;
 for(let c=0;c<p;c++){
  let z=0,H=1;for(let i=0;i<16;i++){z=md(z+c+(i<8?(i&1?0:1):5));H|=1<<z;}
  if(H===U)continue;
  const B=[];
  for(let t=0;t<p;t++){let S=H;for(let j=1;j<=8;j++)S|=1<<md(z+j*(c+t));if(S!==U)B.push([t,U^S]);}
  const adj=(i,j)=>!(B[i][1]&B[j][1]);
  const E=[];for(let i=0;i<B.length;i++)for(let j=i+1;j<B.length;j++)if(adj(i,j))E.push([i,j]);
  const compat=([i,j],[a,b])=>i!==a&&i!==b&&j!==a&&j!==b&&!adj(i,a)&&!adj(i,b)&&!adj(j,a)&&!adj(j,b);
  function go(T,E){
   if(T.length===k){
    const M=Array.from({length:k+1},()=>0);let minimal=Array.from({length:k+1},()=>0);
    const choices=T.map(e=>e.map(i=>B[i][1]));
    function walk(i,h,d,used){
     if(!h){
      if(used.every((_,j)=>used.reduce((w,v,l)=>j===l?w:w&v,U^H)))minimal[d]++;
      return; 
     }
     if(i===k){M[d]++;return;}
     walk(i+1,h,d,used);
     for(const a of choices[i])walk(i+1,h&a,d+1,[...used,a]);
    }
    walk(0,U^H,0,[]);
    // Count all minimal failing transversals independently; early stop above may omit a subset ending later only if already nonminimal.
    const key=M.join(',');const r=records.get(key)||{M,c,T:T.map(e=>e.map(i=>B[i][0])),count:0,minimal};
    r.count++;records.set(key,r);
    return;
   }
   for(let i=0;i<=E.length-(k-T.length);i++)go(T.concat([E[i]]),E.slice(i+1).filter(e=>compat(E[i],e)));
  }
  go([],E)
 }
 const all=[...records.values()];
 const envelope=Array.from({length:k+1},(_,j)=>Math.max(...all.map(r=>r.M[j])));
 return {p,k,number:all.length,envelope,best:all.filter(r=>String(r.M)===String(envelope))};
}
const result=[[11,1],[13,2],[17,7],[19,4],[23,2]].map(a=>row(...a));
if(!result.every(r=>r.best.length))throw Error('no simultaneous envelope');
if(result.map(r=>r.envelope.join(',')).join(';')!=='1,2;1,4,4;1,14,84,231,271,168,56,8;1,8,24,23,6;1,4,4')throw Error('rows');
let v=[1];
for(const r of result){const t=Array(v.length+r.envelope.length-1).fill(0);v.forEach((x,i)=>r.envelope.forEach((y,j)=>t[i+j]+=x*y));v=t;}
if(v[3]!==4422||v[16]!==1536||v.reduce((a,b)=>a+b,0)!==12549978)throw Error('product');
console.log(result,v);
```

This is an exact finite result for wheel admissibility among synthetic tapes, not for consecutive primes.
