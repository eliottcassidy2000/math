# Height-three ancestry on a small-gap cone

The [ordered residue-rise budget](https://github.com/eliottcassidy2000/abstract-structures/blob/d326a42a28101cfa687ecb8b177b8125ced825f2/cards/marked-ray-escape/gilbreath-boundary-residue-rise-budget.md) makes the lowest tiers rigid. A normalized height-2 origin cannot stay orange on the first step of a positive half-gap tape. A height-3 origin must first skip 1 (a twin gap), then skip only zeros for as long as it stays orange. All half-gaps in its cone must be odd: the first pair is odd and every new zero sibling has Pascal parity linear in the enlarged base, with coefficient one on the new endpoint and all other base inputs odd. This explains why the actual wall, whose initial normalized base contains 1,1,2, never receives this tier at depth at least two. Here we study *off-wall* survival, where the parity test does not help.

## Exact backwards rib update

Suppose an existing width-n base has reached height 2 from a height-3 origin. To append at the left, the required new sibling has width n on the extended base. Drop the rightmost old gap and read the left boundary of the resulting old triangle, from the top gap to its apex; call these entries c[0],...,c[n-2]. The new sibling is the result of composing the folds x↦|x−c[j]| on the new gap x, in increasing j. It must be zero. Starting from zero, invert each fold in reverse order by replacing h with the nonnegative members of {c[j]−h,c[j]+h}. Finally discard x=0. Appending on the right uses reversal. This generates every possible child and only legal zero-sibling children; deduplicating base words loses no future transitions. The mechanism is [marked ray inversion](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/cross-fold-seams/README.md), plus the same finite-wheel notion as [rootless wheel colors](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-rootless-wheel-colors.md). It retains integer zeros, not only Pascal parity.

## Sharp wheel-model lifetimes under cap 5

Start with (3,1) and (1,3); keep only gaps at most 5 and filter each prefix by the wheel. For half-gaps a, the prime offsets are 0 and twice the successive partial sums of a. At each screened prime their residues must omit at least one class. The condition is hereditary under extension (shifting every residue by the same amount does not change the occupied-class count).
    
| Wheel | Widest base | Count at that width | Max depth |
|---|---:|---:|---:|
| 3,5,7 | 29 | 40 | 28 |
| 3,5,7,11,13 | 29 | 14 | 28 |
| all primes | 28 | 20 | 27 |

Adding 17 kills every width-29 survivor. The width-28 survivors are checked through 29; larger primes cannot be exhausted by 29 points. One all-prime-admissible witness is (3,5,3,3,1,3,5,3,3,1,3,3,3,5,1,5,3,3,3,1,3,3,5,3,1,3,3,5). Hence actual consecutive primes above 17 with every gap at most 10 cannot support such an origin to depth 28. Sharpness is for the wheel model, not claimed for actual prime tuples. Also, a depth-four survivor above 5 already requires a gap of exactly 10 in its first five gaps: the admissible width-five children are (3,3,3,1,5), (5,3,3,1,3), (3,3,1,3,5) and reversals. The bound here uses primality, not the global neighbor cap.

## Real primes, uncapped finite census

Sieve below 20,000,000. From all 26,940 adjacent (3,1)/(1,3) pairs, take every legal extension within the sieve prefix, now testing actual skipped sibling heights. The longest route has depth 13, starts its width-14 interval at prime 521, and starts its ancestry at the gap after 563. Its outward extension word is RLRRRLLLRRRRL and its base is (1,9,3,5,3,3,1,3,5,3,3,1,3,3). This shows ripe height-three cones can live far longer away from the wall than they can at the wall. No claim is made for higher origin tiers or for unrestricted depths away from the wall.

## Exact replays (JavaScript)

```js
console.log((() => {
const D=a=>a.slice(1).map((v,i)=>Math.abs(v-a[i]));
// a has apex 2. New sibling in next step uses all but the opposite last entry of a.
function options(a,rev){
 let r=(rev?[...a].reverse():a).slice(0,-1), rib=[];
 while(r.length){rib.push(r[0]);r=D(r);}
 let xs=[0]; for(let j=rib.length-1;j>=0;j--){let c=rib[j];xs=[...new Set(xs.flatMap(h=>[c+h,c-h]).filter(x=>x>=0))]}
 return xs.filter(x=>x>0).map(x=>rev?[...a,x]:[x,...a]);
}
function admiss(a,primes){
 let x=0, sums=[0];for(const v of a){x+=2*v;sums.push(x);}
 return primes.every(p=>new Set(sums.map(x=>x%p)).size<p);
}
function run(primes,max,cap){
 let q=new Map([['3,1',[3,1]],['1,3',[1,3]]]), out=[];
 for(let n=2;n<=max;n++){
 out.push([n,q.size,[...q.values()].reduce((v,a)=>Math.max(v,...a),0),[...q.keys()].slice(0,4)]); if(!q.size)break;
 let r=new Map;for(const a of q.values())for(const rev of [false,true])for(const b of options(a,rev))if(Math.max(...b)<=cap&&admiss(b,primes))r.set(b.join(','),b);q=r;
 }return out;
}
return [[3,5,7],[3,5,7,11,13],[3,5,7,11,13,17,19,23,29]].map(ps=>[ps,run(ps,30,5)]);
})());
console.log((() => {
const N=20_000_000, a=new Uint8Array(N+1);for(let p=2;p*p<=N;p++)if(!a[p])for(let j=p*p;j<=N;j+=p)a[j]=1;
const p=[];for(let i=3;i<=N;i+=2)if(!a[i])p.push(i);
const g=p.slice(1).map((v,i)=>(v-p[i])/2), log=[], witness={};let Q=new Map;
for(let i=0;i+1<g.length;i++)if((g[i]===1&&g[i+1]===3)||(g[i]===3&&g[i+1]===1))Q.set(i,{seed:g[i]===3?i:i+1,history:g[i]===3?"R":"L"});
function apex(i,k){const b=g.slice(i,i+k);for(let m=k-1;m>0;m--)for(let j=0;j<m;j++)b[j]=Math.abs(b[j]-b[j+1]);return b[0];}
for(let k=2;Q.size;k++){log.push([k,Q.size]);for(const [i,v] of Q){witness[k]={p:p[i],g:g.slice(i,i+k),...v,seed:p[v.seed]};break;}const next=new Map;for(const [i,v] of Q){if(i>0&&apex(i-1,k)===0&&!next.has(i-1))next.set(i-1,{seed:v.seed,history:v.history+"L"});if(i+k<g.length&&apex(i+1,k)===0&&!next.has(i))next.set(i,{seed:v.seed,history:v.history+"R"});}Q=next;}
return {log,final:witness[log.at(-1)[0]],at5:witness[5],primeCount:p.length,last:p.at(-1)};
})());
```
