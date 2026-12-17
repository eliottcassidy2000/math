# Exact fixed-span precision cutoff for the synthetic depth-eight Gilbreath wall

Extend the [minimal common-wheel first-exit alias](gilbreath-marked-dyadic-wall-first-exit-minimum-prime-gap-alias.md). Prepend the synthetic 1 to twice the seven positive half-gaps. Lock the first seven left heights to 1, require final heights 1 and 3, and compare two tapes at the same total span. Only count pairs whose union of prime offsets is admissible. Then the full sharpened precision census at depth 8 is:

| Half-gap modulus | Minimum full span | Unordered minimizing pairs |
|---:|---:|---:|
| 2 | 36 | 1 |
| 4 | 50 | 2 |
| 8 | 56 | 1 |
| 16 | 132 | 1 |
| 32 or higher power of 2 | impossible | 0 |

These are half-gap moduli; modulus 8 corresponds to the even-gap word mod 16. The span-56 minimizer is actually realized by consecutive primes at starts 289841 and 39322301: (1,2,3,3,6,9,4) and (1,2,3,3,6,1,12). A span-50 minimizer is realized at starts 27305561 and 195731: (1,2,1,2,4,9,6) and (1,2,1,2,4,5,10). The span-132 proof is an admissible formal witness, not a claim of actual consecutive prime realizations. No result drops the synthetic seed.

## Invert the last column, not a bounded composition search

For any already chosen gap prefix, let t be its absolute-difference right edge starting at the last top entry and ending at its apex. Appending a new gap b gives the new right edge by iterating s↦|s−t_j|, starting at s=b. The only nonnegative inverse branches for a target v are t_j+v and, when t_j≥v, t_j−v. Reverse the entire edge and discard zero at the initial gap. Require each prefix apex to be 0 or 1 until the final gap; this is equivalent to keeping the wall at 1 at each earlier step. At the final step enumerate target drivers 0,1,2 only; 0 or 1 gives height 1, and 2 gives height 3. These inverse sets are exact and finite without any input or span cap.

The surviving prefix counts through length six are 1,2,6,27,180,1786. Compare tapes by identical span and residue word; check the union for primes through 13, since each tape has eight offsets and the union shares both endpoints, so it has at most 14 sites. Thus ruling out modulus 32 also rules out every higher power of two. The earlier prefix may still differ in exact height on its interior even when every boundary height so far and every input residue agree.

## Exact replay

```js
const got = (()=>{

function extend(tri,b){
 let s=[b];for(let j=0;j<tri.length;j++)s.push(Math.abs(s[j]-tri[j]));return s;
}
function invert(tri,h){
 let s=[h];for(let j=tri.length-1;j>=0;j--){
 let t=new Set;for(const v of s){t.add(tri[j]+v);if(tri[j]>=v)t.add(tri[j]-v);}s=[...t];}
 return s.filter(v=>v>0);
}
let rows=[[[],[]]], stats=[];
for(let n=1;n<=7;n++){
 const next=[];
 for(const [g,t] of rows)for(let h=0;h<2;h++)for(const j of invert(t,h))next.push([[...g,j],extend(t,j)]);
 stats.push([n,next.length,next.reduce((m,v)=>Math.max(m,v[0].at(-1)),0)]);
 if(n===7)break;
 rows=next;
}
let map=new Map,out={};
function offs(g){return g.reduce((a,x)=>[...a,a.at(-1)+2*x],[0]);}
function ok(o){return [2,3,5,7,11,13].every(p=>new Set(o.map(x=>x%p)).size<p);}
const counts={};
for(const [g,t] of rows)for(let h=0;h<3;h++)for(const j of invert(t,h)){
 const l=[...g,j],o=offs(l),sum=o.at(-1);
 if(!ok(o))continue;
 for(const mod of [2,4,8,16,32,64]){
  const k=[mod,sum,...l.map(x=>x%mod)].join(), list=map.get(k)??[];
  
  for(const [old,is] of list)if((is===2)!==(h===2)&&ok([...offs(old),...o])){if(!out[mod]||sum<out[mod].sum){out[mod]={sum,pair:[old,l],h:[is,h]};counts[mod]=0;}if(sum===out[mod].sum)counts[mod]++;}
  list.push([l,h]);map.set(k,list);
 }}
return {stats,out,counts};
})();
if(JSON.stringify(got.counts)!==JSON.stringify({2:1,4:2,8:1,16:1}))throw Error("counts");
if(String(Object.values(got.out).map(x=>x.sum))!=="36,50,56,132")throw Error("spans");
function prime(n){if(n<2)return false;for(let k=2;k*k<=n;k++)if(n%k===0)return false;return true;}
for(const [p,g] of [
 [27305561,[1,2,1,2,4,9,6]],[195731,[1,2,1,2,4,5,10]],
 [289841,[1,2,3,3,6,9,4]],[39322301,[1,2,3,3,6,1,12]]
]){
 const o=g.reduce((a,x)=>[...a,a.at(-1)+2*x],[0]);
 const actual=Array.from({length:o.at(-1)+1},(_,i)=>i).filter(i=>prime(p+i));
 if(String(actual)!==String(o))throw Error(p);
}
```
