# Foreign-tile repair tariffs at transversal wheel primes

The [equal-ratio 3617 minimum is already fully unique](https://github.com/eliottcassidy2000/math/blob/ee7c523bc92c4f383b1c50dbb0f57fab84420555/research/gilbreath-3617-equal-ratio-full-minimum-uniqueness.md). The [one-, two-, and three-deletion search at that ratio](https://github.com/eliottcassidy2000/math/blob/41e3ca8907883fb9d4597d5311cad5e973e4738f/research/gilbreath-3617-exact-one-two-three-deletion-repairs.md) prices nearby nonminimal families. Here the tariff becomes uniform across large transversal primes when the prefix is the **one-extra-address ratio C/K=−1/2**. In that ratio, the prefix contains one complete reference tile and just one extra nonzero address.

At every eighth-power transversal prime p>4608 the cheapest way to replace one reference arm uses **three** foreign arms if the extra address lies in lane 5 or 7 of its reference tile, and **four** otherwise. Replacing two uses **five** or **six**, respectively. The same conclusions hold at 3617 by the direct modular replay. When the extra address is deliberately not used in a deletion, the exact costs are four and six. These results fix the number of deleted reference tiles, leave every other reference arm in place, and count only added arms outside the reference coset. They do not assert anything about consecutive primes.

## A width-independent one-deletion rule

Let the stencil be 1,…,b, with distinct cosets in a subgroup quotient of order b, and suppose p>b². Two ratios i/j of stencil indices are equal modulo p exactly when their reduced positive rational values are equal. Rescale the deleted tile to step 1. A foreign tile that meets it has step a/c with gcd(a,c)=1, a,c≤b, a≠c. Its footprint in the deleted tile is exactly
```
{a, 2a, ..., floor(b/max(a,c))·a}.
```
Every such nonidentity ratio is foreign because the stencil indices have different colors. If a=1, the footprint is contained in the initial half {1,…,floor(b/2)}, attained at step 1/2. If a≥2, it is contained in the multiples of some prime divisor q of a up to b, attained at step q. The exact repair price for any demanded subset of lanes is therefore a set cover by just the initial half and the prime-multiple sets. This is valid even for an arbitrary prefix, provided only one reference tile is removed and all the retained reference tiles are disjoint from its surviving demands.

For b=8 the maximal footprints are {1,2,3,4}, {2,4,6,8}, {3,6}, {5}, {7}. Thus lanes 5 and 7 each always need their own foreign tile, and the smooth part needs two if no lane or just one lane is removed. The tariff as a function of the single rescued lane j=0,…,8 (0 means no rescue) is 4,4,4,4,4,3,4,3,4. In the ratio −1/2 the extra address is −71/2 and the dropped tile step is −9/2, so its owner's lane j is determined by the eighth-power color of 71/9. This gives j=5 at 3617. The base tiling-prime Kummer masks in [the density proof](https://github.com/eliottcassidy2000/math/blob/321b7e08228542ddc50d983250a85069d761e5c9/research/gilbreath-width-eight-eighth-power-wheel-exact-obstruction-arity.md) acquire an independent color for 71 by valuation at that prime. Consequently the cheap lanes 5 and 7 together have relative density 1/4 among the transversal primes, by [Chebotarev](https://www.college-de-france.fr/media/jean-pierre-serre/UPL9140953003901187132_14___Lectures_on_N_X.pdf#page=137).

## Why two deletions only need 46 rational separations per color pattern

If there is no foreign tile touching both deleted tiles then the costs add independently. Otherwise, for deleted steps 1 and r, a shared step must have the form x=r·y with both x and y nonidentity fractions of two stencil entries. Thus r=x/y has numerator and denominator at most 64. When p>4096 two such ratios cannot collide after reduction unless rationally equal. The owner of the second deleted tile lies in the original step coset iff r has color zero. The color of each possible rational is a linear combination of the four colors of 2,3,5,7. There are sixteen possible base choices: color(2)=2 or 6, color(3) odd, and the colors of 5 and 7 are the two remaining odd colors besides those of 3 and 6. For each choice, exactly 46 nonidentity rational separations can share a foreign tile. Enumerate them; for each, join the two eight-bit footprint banks by equality of their actual rational steps and solve the resulting at-most-16-bit covering problem. The replay gives two-deletion minima 6,6,6,6,6,5,6,5,6 as a function of the rescued lane. With no rescue, only the two reciprocal separations 7/10 and 10/7, or the two reciprocal separations 5/14 and 14/5, attain six, depending on the color pattern.

These arithmetic minima are attainable on the actual wheel. If neither deletion uses the extra address, choose a common step in the reference coset avoiding the dropped step and the extra-address owner for both positions. This excludes at most four choices. If the first deletion uses the extra address, its step relative to the dropped step is 71/(9j), and the second is allowed unless r=9j/71 modulo p. Such equality cannot hold over the rationals for a fraction of height at most 64, and the numerator of the difference in a cross multiplication has absolute value at most 4608. Hence none of the winning separations is lost on p>4608. The same finite covering check modulo 3617, with the prohibited separation removed, gives five at its actual lane 5 and six without rescue.

## Replay

```js
function pow(x,n,p){let a=1;while(n){if(n%2)a=a*x%p;x=x*x%p;n=Math.floor(n/2);}return a;}
function gcd(a,b){return b?gcd(b,a%b):a;}
function inv(a,m){let b=m,v=1,w=0;while(b){const q=Math.floor(a/b);[a,b]=[b,a-q*b];[v,w]=[w,v-q*w];}return a===1?(v%m+m)%m:0;}

function rational(){
 const gcd=(a,b)=>b?gcd(b,a%b):a,key=(a,b)=>{let g=gcd(a,b);return a/g+'/'+b/g;},read=s=>s.split('/').map(Number);
 const Q=new Map;
 for(let i=1;i<=8;i++)for(let j=1;j<=8;j++)if(i!==j){
  const k=key(i,j);Q.set(k,(Q.get(k)??0)|1<<(i-1));}
 const support=[...Q.keys()], rows=[],unique=[];
 for(const a of [2,6])for(const b of [1,3,5,7]){
  const Z=[1,3,5,7].filter(t=>t!==b&&t!==((a+b)%8));
  for(const [c,d] of [Z,Z.slice().reverse()]){
   const theta=[0,0,a,b,2*a,c,a+b,d,3*a].map(t=>t%8);
   const chi=x=>{let s=0;for(const k of [2,3,5,7])while(x%k===0){x/=k;s+=theta[k];}if(x!==1)throw Error('unexpected factor');return s%8;};
   const cand=new Set;
   for(const x of support)for(const y of support)if(x!==y){const [u,v]=read(x),[w,z]=read(y);if((chi(u)-chi(v)-chi(w)+chi(z))%8===0)cand.add(key(u*z,v*w));}
   const best=Array(9).fill(99),W=Array.from({length:9},()=>[]);
   for(const r of cand){
    const [a,b]=read(r), V=new Map(Q);
    for(const [x,mask] of Q){const [u,v]=read(x),k=key(a*u,b*v);V.set(k,(V.get(k)??0)|(mask<<8));}
    const masks=[...new Set(V.values())],P=masks.filter(x=>!masks.some(y=>x!==y&&(x&y)===x));
    const H=Array.from({length:16},(_,i)=>P.filter(x=>x>>i&1)),M=new Map([[0,0]]);
    function solve(z){if(M.has(z))return M.get(z);let d=null;for(let i=0;i<16;i++)if(z>>i&1&&(!d||H[i].length<d.length))d=H[i];
     const v=1+Math.min(...d.map(x=>solve(z&~x)));M.set(z,v);return v;}
    for(let j=0;j<=8;j++){
     const t=65535^(j?1<<(j-1):0),v=solve(t);
     if(v<best[j]){best[j]=v;W[j]=[];} if(v===best[j])W[j].push(r);
    }
   }
   rows.push({theta,cand:cand.size,best,W});
  }
 }
 return rows;
}
function deleteOne(){
 const Q=new Map;for(let i=1;i<=8;i++)for(let j=1;j<=8;j++)if(i!==j){const g=gcd(i,j),a=i/g,b=j/g,key=a+"/"+b;Q.set(key,(Q.get(key)??0)|(1<<(i-1)));}
 const dist=Array(256).fill(99);dist[0]=0;
 for(let s=0;s<256;s++)for(const v of Q.values())dist[s|v]=Math.min(dist[s|v],dist[s]+1);
 const results=Array.from({length:9},(_,j)=>Math.min(...dist.filter((_,k)=>((255^(j?1<<(j-1):0))&k)===(255^(j?1<<(j-1):0)))));
 return results;
}
function repairTwo(p,h=0,stem=false){
 // stem means first deleted tile is the owner of the single extra cell; h is its lane.
 const m=(p-1)/8,colors=Array.from({length:8},(_,i)=>pow(i+1,m,p));
 const frac=new Map,inv=Array.from({length:8},(_,i)=>pow(i+1,p-2,p));for(let i=1;i<=8;i++)for(let j=1;j<=8;j++)if(i!==j){
 const x=i*inv[j-1]%p;frac.set(x,(frac.get(x)??0)|1<<(i-1));}
 const U=[...frac.keys()],rho=new Set,win=[];
 for(const x of U)for(const y of U)if(x!==y&&pow(x,m,p)===pow(y,m,p))rho.add(x*pow(y,p-2,p)%p);
 if(stem)rho.delete(9*h*pow(71,p-2,p)%p);
 let best=99;
 for(const r of rho){
  const V=new Map(frac);for(const [x,a] of frac){const y=x*r%p;V.set(y,(V.get(y)??0)|(a<<8));}
  const target=65535^(h?1<<(h-1):0),P=[...new Set(V.values())].map(v=>v&target).filter(Boolean),D=[...new Set(P)].filter(a=>!P.some(b=>a!==b&&(a&b)===a));
  const per=Array.from({length:16},(_,i)=>D.filter(x=>x>>i&1)),F=new Map([[0,0]]);
  function f(q){if(F.has(q))return F.get(q);let block=null;for(let i=0;i<16;i++)if(q>>i&1&&(!block||per[i].length<block.length))block=per[i];
   const z=1+Math.min(...block.map(y=>f(q&~y)));F.set(q,z);return z;
  }
  const z=f(target);if(z<best){best=z;win.length=0;}if(best===z)win.push(r);
 }
 return [best,win];
}
if(String(deleteOne())!=="4,4,4,4,4,3,4,3,4")throw Error("one");
const C=rational();
if(C.length!==16||C.some(a=>a.cand!==46||String(a.best)!=="6,6,6,6,6,5,6,5,6"))throw Error("two");
if(C.some(a=>!["7/10,10/7","5/14,14/5"].includes(a.W[0].join())))throw Error("separations");
if(repairTwo(3617,0,false)[0]!==6||repairTwo(3617,5,true)[0]!==5)throw Error("3617");
```
