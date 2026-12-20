# The shortest depth-nine score-six tapes and their prime-adjacency test

At depth nine, put H=max(g), M=H−1, require ninth absolute difference H−3=M−2, and define the score as min(g₀−1,g₉−1,H−g₀,H−g₉). The [depth-nine bound](https://github.com/eliottcassidy2000/math/commit/46694c62bb7f1daf99e31c61b50b35500f5cfb5a) allows score at most six in its admissible model and gives M=2 mod 3. Here is the complete bounded-span census through 460 up to reflection. The full prime-label scan is through right endpoint 10¹⁰; the final column is the minimum number of intervening primes among those all-label hits.

| Full span | Half-gaps | M | Apex | All-label forward/reflected | Min. extras |
|---:|---|---:|---:|---|---:|
| 200 | 7,9,12,14,15,15,1,15,3,9 | 14 | 12 | 0/0 | none |
| 390 | 19,21,24,26,27,27,1,26,3,21 | 26 | 24 | 1/1 | 11 |
| 392 | 19,21,24,26,27,27,1,27,3,21 | 26 | 24 | 1/4 | 14 |
| 440 | 22,24,27,29,30,30,1,30,3,24 | 29 | 27 | 2/1 | 14 |

None of those ten label hits is consecutive. The [separate actual all-tape census](https://github.com/eliottcassidy2000/math/commit/f244c182ae03cf761ac4c5a7b4cc985eeaccdd0c) through 5 billion found score three, not six. This is not a test of the full Gilbreath leading-one conjecture.

## Bound and replay

Score at least six requires endpoints at least 7 and at most H−6, so a maximum H is interior. The other seven entries are at least one. Thus sum(g)≥M+22 and M≤B−22 for span at most 2B; M=14,17,… after the mod-3 test. For n≥13 an all-label prime block cannot use any of the residue zero exceptions p≤11. For starts at 3,5,7,11, a score-six block cannot be consecutive because its first gap is at least 14. Wheel admissibility itself just means omitting a residue for p=3,5,7,11; p=2 is automatic for even offsets, and larger primes have more residues than the 11 labels.

The inverse absolute-difference cone uses a high-parent branch at each row. The high parent equals the child plus the low parent, so the nine low parents and terminal slack below M sum to two. Take all such weak compositions, all nontrivial marked left/right high-parent paths up to reflection, and grow the two side strips by taking each new neighbor as the current value plus or minus the old row entry. An all-one-side path cannot have normalized end entries in [6,M−6], since the marked high leaf would be at an endpoint with normalized value ≥M−2. The span restriction on a side is monotone under joining, and the two mod-3 strip masks must share one start residue. The implementation then checks the apex, the attained cap and the remaining wheel directly. It gives 12 oriented-after-symmetry joins through 460 before the wheel primes 5,7,11, and the four surviving words above. Reverse orientations separately in the prime test.

```js
function run(B){
let plans=[],N=0,R=new Map();
function comp(a,left){if(a.length===9){plans.push([...a,left]);return;}for(let x=0;x<=left;x++)comp([...a,x],left-x);}
comp([],2);
let primes=[3,5,7,11];
function good(g){let o=[0];for(const x of g)o.push(o.at(-1)+2*x);return primes.every(p=>new Set(o.map(x=>x%p)).size<p);}
for(let M=14;M<=B-22;M+=3)for(let w=1;w<256;w++)for(let loss of plans){
let rem=[2];for(let k=0;k<9;k++)rem.push(rem[k]-loss[k]);let mark=M-rem[9];
function side(s){let rows=[[]];for(let k=0;k<9;k++){let turn=w>>k&1, next=[];
for(let row of rows){let start=turn===s?M-rem[k+1]:loss[k];
function build(i,d,a,total){if(total>B-mark-1)return;if(i===row.length){ next.push(a);return;}let q=row[i];for(let v of q?[d-q,d+q]:[d])if(v>=0&&v<=M)build(i+1,v,[...a,v],total+v+1);}
build(0,start,turn===s?[]:[start],turn===s?0:start+1);}
rows=next;}
return rows.filter(a=>a.length&&a.at(-1)>=6&&a.at(-1)<=M-6).map(a=>{let sum=a.reduce((v,x)=>v+x+1,0);let bits=0;for(let A of [1,2]){let z=A+(s?2*(mark+1):0),ok=true;for(let g of a){z+= (s?2:-2)*(g+1);if(z%3===0){ok=false;break;}}if(ok&&z%3!==0)bits|=1<<A;}return {a,sum,bits};}).filter(q=>q.bits);}
const l=side(0);if(!l.length)continue;const rt=side(1);for(let x of l)for(let y of rt){if(!(x.bits&y.bits)||x.sum+y.sum+mark+1>B)continue;let g=[...x.a.slice().reverse(),mark,...y.a].map(v=>v+1);if(g.length!==10||Math.max(...g)!==M+1)continue;let row=g;while(row.length>1)row=row.slice(1).map((v,i)=>Math.abs(v-row[i]));if(row[0]!==M-2)continue;N++;if(!good(g))continue;const flip=g.slice().reverse();const key=[g.join(),flip.join()].sort()[0];R.set(key,{g,span:2*(x.sum+y.sum+mark+1),M,apex:row[0]});}}
return {N,words:[...R.values()].sort((x,y)=>x.span-y.span)};
}

function scan(g,X){
const c=new Uint8Array(Math.floor(Math.sqrt(X))+1), P=[];
for(let i=2;i<c.length;i++)if(!c[i]){P.push(i);if(i*i<c.length)for(let j=i*i;j<c.length;j+=i)c[j]=1;}
const prime=n=>{if(n<2)return false;for(let p of P){if(p*p>n)return true;if(n%p===0)return n===p;}return true;};
let o=[0];for(const x of g)o.push(o.at(-1)+2*x);
let span=o.at(-1), target=new Set(o), R=[0],m=1;
for(let p of P.filter(p=>p<=29)){let ok=new Uint8Array(p).fill(1);for(let x of o)ok[(p-x%p)%p]=0;let S=[];for(let r of R)for(let j=0;j<p;j++){const x=r+j*m;if(ok[x%p])S.push(x);}R=S;m*=p;}
const small=P.filter(p=>p>29&&p<=173);
let masks=small.map(p=>{let a=new Uint8Array(p).fill(1);for(let x of o)a[(p-x%p)%p]=0;return a;});
const all=[],primeRecord={count:0};
function test(n){if(!o.every(x=>prime(n+x)))return;let extras=[];for(let j=2;j<span;j+=2)if(!target.has(j)&&prime(n+j))extras.push(j);all.push({n,extras});}
for(let n=3;n<500;n+=2)test(n);
for(let r of R)for(let n=r;n<=X-span;n+=m){if(n<500)continue;let k=0;while(k<small.length&&masks[k][n%small[k]])k++;if(k===small.length)test(n);}
return {span,wheel:R.length,all};
}

const words=run(230).words;
console.log(words);
for(const {g} of words) console.log(scan(g,10**10),scan(g.slice().reverse(),10**10));
```

## Extended shortest-tape scan and composite fence

The shortest tape has offsets (0,14,32,56,84,114,144,146,176,182,200). A separate two-orientation scan through right endpoint 10¹¹ found exactly three all-label hits, none consecutive:
- forward 25,760,282,627, extras at 24,62,102,120,170,186,192;
- reflected 10,741,766,393, extras at 50,68,78,140,150;
- reflected 22,509,993,773, extras at 66,134,138,156,170.

Replay by calling the same scanner at 10¹¹ on the shortest tape and its reverse. The half-gap endpoints and apex are identical after reflection. A close *non-hit* starts at 94,143,654,047: the only composite target is at +14 (94,143,654,061 = 9403 × 10012087), and the sole extra prime is at +102.

Using the [composite-fence method](https://github.com/eliottcassidy2000/math/blob/4d530e7ef9c858b7691418d39a18d444cd3a4c0e/research/gilbreath-seven-gap-shift-six-fractional-cap-53.md), the forward progression
```
n ≡ 401660550142020345859998876017
    (mod 3217644767340672907899084554130)
```
makes every non-target interior integer composite for large positive n. For even offsets check divisibility by a prime ≤79; odd offsets are even. The modulus is the product of the primes through 79, and none divides a target on that progression. Every prime beyond 79 sees 11 forms and so has a free residue. Dickson for those 11 linear forms would give infinitely many genuinely consecutive copies, but admissibility plus the fence alone does not guarantee one.

Archive cross-links: [marked first-hit cones](https://github.com/eliottcassidy2000/math/commit/0feb088178100a566766539ab948341f1fdef536) justify retaining the side path as well as the apex; [guarded addresses](https://github.com/eliottcassidy2000/math/commit/a2091d94da3c06b1a62f2b3ef3fc401d05f146c6) separate protected target slots from the composite receivers; [gluing versus local passes](https://github.com/eliottcassidy2000/math/commit/9f052ff5326c397f2ad4acab752b682d805f5923) explains why the two sides must share the same starting residue.
