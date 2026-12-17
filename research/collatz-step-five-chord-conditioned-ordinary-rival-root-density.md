# Exact square-chord root coverage through 42 ordinary inverses at step five

At step five of the depth-64 no-111 corridor, pin the square chord but do **not** ask the fresh smaller source to be square. The [first valid word has length 24](https://github.com/eliottcassidy2000/math/blob/2c671f8d1451d309e05284bcb034f0f829b0614a/research/collatz-step-five-chord-ordinary-rival-sharp-24.md). The [unrestricted ternary count through 29](https://github.com/eliottcassidy2000/math/blob/6051a7ddeb5968a9e128d6591af701ff89bb6722/research/collatz-depth64-step-five-sharp-29-square-rival-every-class.md) is a different measure: it counts seed classes before imposing the chord. Here is the exact fraction of **chord roots** served on any one of the 74,130 named dyadic classes, in the large-root limit.

| inverse budget | disjoint ternary seed cylinders | chord-root classes served |
|---|---:|---:|
| through 23 | 0 | 0 |
| 24–26 | 1 | 2 / 3^12 |
| 27–29 | 13 | 42 / 3^14 |
| 30–32 | 115 | 582 / 3^16 |
| 33–34 | 877 | 6770 / 3^18 |
| 35–37 | 6,218 | 31116 / 3^19 |
| 38–40 | 37,018 | 342828 / 3^21 |
| 41–42 | 229,830 | 3481228 / 3^23 |

Even at 42 this covers only about **0.00370% of the square chords**. This is not a bound for longer joins, other landings, or general descent. The class u≡1 mod 3^23 is still completely missed by these contracting words and contains infinitely many chord seeds on every dyadic class.

## Count the roots, not the seed residues

Write x=507+512u. At step five the chord is Q²=1793+1808u. A reverse word has one ternary integrality class u=r mod 3^k or is impossible. Keep it if its slope relative to the seed is strictly below one. For any fixed budget, finite intercepts affect at most a bounded set of small seeds, so they do not affect the fractions. Equal slopes are impossible: equality of the 2- and 3-powers would require total inverse length 5 and four odd inverses, but the first two moves are even. Expanding words eventually cannot be smaller.

In the reverse tree, an odd inverse with coefficient divisible by 3 is available on the entire current class or nowhere. Otherwise refine by the one correcting trit. Freshness excludes the odd inverse at the root. Prune if even a suffix of all odd inverses cannot contract. Also discard a ternary cylinder as soon as its chord has no root modulo that cylinder's modulus; no refinement can restore it. All choices use the same seed parameter.

For each budget, retain only the maximal cylinders under containment. Their preimages under the square chord map are disjoint. For c=1793+1808r mod 3^k, the number of roots is 3^⌊k/2⌋ if c=0; otherwise for v=v₃(c)<k it is zero unless v is even and the unit is 1 mod 3, in which case it is 2·3^(v/2). Sum these counts after lifting to the largest modulus in the retained bank. The normalized fractions are valid on each dyadic seed class because every such class restricts the root only modulo 2^59, and the other condition Q≡±18 mod 113 is also coprime to 3. For example, at budget 42 the root numerator splits by v₃(Q)=0,1,2,3 as 3,432,394; 47,790; 936; 108. Weighting every live seed residue by two would undercount.

The missed class follows from the replay's containment check. On u≡1 mod 3^23, the chord residue 3601 is a square unit, so the other two root constraints can still be imposed by CRT. The finite fraction counts actual square chords (using the natural ordering of positive Q), not a heuristic density of integer u.

## Exact replay

```js
function run(R){
const X=507n,D=512n,Y=(81n*X+85n)/32n,V=1296n,C=X+Y,B=D+V;
const p3=[1n],p2=[1n];for(let i=0;i<=R;i++){p3.push(p3.at(-1)*3n);p2.push(p2.at(-1)*2n);}
const mod=(a,b)=>(a%b+b)%b;
const masks=Array.from({length:R+1},()=>new Map());
let visits=0, eligible=0;
function roots(r,k){
 const m=p3[k];let a=mod(C+B*r,m),v=0;if(!a)return p3[Math.floor(k/2)];
 while(a%3n===0n){a/=3n;v++;}
 return v%2||a%3n!==1n?0n:2n*p3[v/2];
}
function visit(b,a,r,k,j){
 visits++;
 const m=p3[k], S=D*m;
 if(a*p2[R-j]>=S*p3[R-j])return;
 const z=roots(r,k);if(!z)return;
 if(j&&a<S){eligible++;const t=masks[j].get(k)??new Set();t.add(r);masks[j].set(k,t);}
 if(j===R)return;
 visit(2n*b,2n*a,r,k,j+1);
 if(!j)return;
 if(a%3n===0n){if(mod(b,3n)===2n)visit((2n*b-1n)/3n,2n*a/3n,r,k,j+1);}
 else{let i=0n;while(mod(b+a*i,3n)!==2n)i++;visit((2n*(b+a*i)-1n)/3n,2n*a,r+m*i,k+1,j+1);}
}
visit(Y,V,0n,0,0);
let U=new Map(),out=[];
for(let j=1;j<=R;j++){
 for(const [k,t] of masks[j]){if(!U.has(k))U.set(k,new Set());for(const r of t)U.get(k).add(r);}
 if(j<22)continue;
 const keep=new Map();let max=0,f=0;
 for(const k of [...U.keys()].sort((a,b)=>a-b))for(const r of U.get(k)){
   if([...keep.keys()].some(l=>keep.get(l).has(r%p3[l])))continue;
   if(!keep.has(k))keep.set(k,new Set());keep.get(k).add(r);max=k;f++;}
 let tot=0n,n=0n,containsOne=false;for(const [k,t] of keep)for(const r of t){
   const q=p3[max-k];n+=q;tot+=roots(r,k)*q;if(r===1n%p3[k])containsOne=true;}
 out.push([j,f,max,String(n),String(tot),containsOne]);
}
return [visits,eligible,out];
}
const [visits,eligible,out]=run(42);
const expected=[
 ["24","12","2"],["27","14","42"],["30","16","582"],["33","18","6770"],
 ["35","19","31116"],["38","21","342828"],["41","23","3481228"]
];
const jumps=out.filter((row,i)=>row[4]!=="0"&&(
 i===0||String(out[i-1].slice(2,5))!==String(row.slice(2,5))))
 .map(r=>[String(r[0]),String(r[2]),r[4]]);
if(String(jumps)!==String(expected)||out.some(r=>r[5])||
   visits!==7207525||eligible!==2143801)throw Error(JSON.stringify([visits,eligible,jumps]));
console.log(out);
```

This is the same distinction as a [marked address versus its readout](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/same-address-descent/README.md): the seed cylinders record inverse legality, while the chord map supplies the multiplicity of root lifts on those same cylinders.
