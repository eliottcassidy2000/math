# The forced shift-three stencil and exact bounded first-hit depths

Let D be the absolute adjacent difference on a tape of nonnegative integers. A column has a first hot depth when its left edge first exceeds 1. The distinction between counting the initial row and counting only positive depths matters. The [depth-three shortest-span work](https://github.com/eliottcassidy2000/math/blob/3a68a8c084cf3261be87833d3f1bb5eafa3ef83f/research/littlewood-gilbreath-translated-first-hot-cone-span-42.md) excludes shifts one and two at depth at least three. At shift three there is an exact local stencil, independent of any prime wheel.

**Forced stencil.** If columns i and i+3 first hit at the same depth r and row r−3 is part of their cold histories, their four entries at that row must be

    (1,2,3,0) → (1,1,3) → (0,2) → 2.

Indeed call those entries (a,b,c,d). Then a,d∈{0,1}, b≤2 from |a−b|≤1, and c≤4 from ||a−b|−|b−c||≤1. For the last output to exceed 1, either the left or right second-difference parent must be large; the left is binary by hypothesis. Testing a,d in 0..1, b in 0..2, c in 0..4 under these conditions leaves only the displayed tuple (replay below).

In particular the left first hit is always **2**. Three columns i,i+3,i+6 cannot have a common first hot depth: the shared row entry at i+3 would have to be both 0 and 1. Neither claim assumes primality. The row condition is automatic at r≥4 in the positive-depth convention, and at r≥3 when depth zero is counted.

## Exact depth maxima with overlapping windows

Use consecutive half-gaps of odd sites, allow at most two ordinary gaps >8 in the **union**, and require at least one common half-gap in the two windows. The following are maxima for *admissible* endpoint sets, not all attained on actual primes. A dash means none. Counting only positive depths:

| ordinary cap | shift 3 | shift 4 | shift 5 | shift 6 | shift 7 | shift 8 |
|---:|---:|---:|---:|---:|---:|---:|
|10|5|4|7|7|7|–|
|12|5|6|11|12|10|13|
|14|5|6|11|12|11|13|

Counting depth zero as well changes these numbers sharply: at cap 10 only shift five survives, at depth 5; at cap 12 only shifts five and six survive, at 5 and 12; at cap 14 only shifts four, five and six survive, at 4, 5 and 12. In particular there is no shift-three pair in that convention at any overlapping depth under these caps.

At shift three and depth five there are 2, 4 and 7 words for the three caps respectively. The shortest, (2,3,1,5,4,3,2,1,5), is known on actual consecutive primes at [19,634,039,797](https://github.com/eliottcassidy2000/math/blob/038e1f86f47d89ae0bca5a42d72862a1fe308ec7/research/gilbreath-shift-three-first-hot-minimum-real-prime-spans.md). Its two first heights are 2 and 3, so it does not answer an equal-height question. Through the cap-14 list the **only** equal-height pair at depth five is (2,3,1,5,4,3,3,2,7); its left edges through positive depth five are (1,1,1,0,2) and (1,0,1,1,2). Its required offsets are 0,4,10,12,22,30,36,42,46,60. Starts congruent to 6,848,857 modulo 9,699,690 make every interloper composite above 19, without obstructing the endpoint forms. The guarded residue is not needed to realize the word: direct search followed by exact trial division gives starts **39,467,229,817; 63,536,789,947; 81,794,053,027**, each on an actual consecutive-prime block. They are certificates for the word, not claims about the cheaper guarded progression. The same search gives at least 23 actual blocks across all seven terminal words below 10^11.

## Why the finite maxima are exhaustive

Use the [hot-parent recursion](https://github.com/eliottcassidy2000/abstract-structures/blob/8adfd61b83dc54e264cd5baee07f0570217391ce/abstract-concepts/gilbreath-two-long-gaps-and-unbounded-separated-gap-cutoffs.md): every hot word has a hot parent, and admissibility and both gap caps pass to subwords. Retain the words alone, dropping the start phases, because we only ask for existence of each local phase. An endpoint set with n+1 sites is admissible iff its offsets do not fill a residue system at any prime ≤n+1. The endpoint parity is fixed and scaling by 2 does not affect coverage at odd primes. Both first-hit words are already in the same hot frontier. Join them on their exact common suffix/prefix, then check admissibility on the union, not independently on the two windows. This also includes unions whose apex is cold. The frontiers end at widths 24, 26 and 27.

```js
const choices=[];
for(let a=0;a<=1;a++)for(let b=0;b<=2;b++)for(let c=0;c<=4;c++)for(let d=0;d<=1;d++){
 const p=Math.abs(a-b),q=Math.abs(b-c),s=Math.abs(c-d);
 if(p<=1&&Math.abs(p-q)<=1&&Math.abs(Math.abs(p-q)-Math.abs(q-s))>1)
   choices.push([a,b,c,d]);
}
if(JSON.stringify(choices)!=="[[1,2,3,0]]")throw Error("stencil");

function audit(C,includeZero=false){
 const primes=[3,5,7,11,13,17,19,23,29,31,37,41],to=w=>Array.from(w,Number);
 function adm(a){
 for(const p of primes){if(p>a.length+1)break;let x=0,m=1;
 if(p<32){const full=2**p-1;for(const v of a){x=(x+v)%p;m|=1<<x;if(m===full)return false;}}
 else {const s=new Set([0]);for(const v of a){x=(x+v)%p;s.add(x);}if(s.size===p)return false;}}
 return true;}
 function D(w){const a=to(w),n=a.length;let f=includeZero&&a[0]>1?0:-1;
 for(let k=n-1;k>0;k--){for(let j=0;j<k;j++)a[j]=Math.abs(a[j+1]-a[j]);if(f<0&&a[0]>1)f=n-k;}
 return [a[0],f];}
 function K(w){let k=0;for(const x of w)if(+x>4)k++;return k;}
 let F=new Map();for(let h=2;h<=C;h++)F.set(String(h),0);
 const best={},steps=[];
 for(let n=1;F.size;n++){
 const A=[...F].filter(([w,f])=>f===n-1).map(x=>x[0]);
 steps.push([n,F.size,A.length]);
 for(let s=3;s<=8&&s<n;s++){
 let hits=0,min=Infinity,nmin=0,first=null,all=[];
 const by=new Map();for(const w of A){const k=w.slice(0,n-s);if(!by.has(k))by.set(k,[]);by.get(k).push(w);}
 for(const w of A)for(const v of by.get(w.slice(s))||[]){
 const u=w+v.slice(-s);
 if(K(u)>2||!adm(to(u)))continue;
 hits++;const span=2*to(u).reduce((a,b)=>a+b,0);
 if(span<min){min=span;nmin=0;first=u;all=[];}if(span===min){nmin++;all.push(u);}
 }
 if(hits)best[s]={depth:n-1,hits,min,nmin,first,words:all.slice(0,30)};
 }
 if(n>=32)throw Error('overrun');
 const G=new Map(),seen=new Set();
 function add(w){if(seen.has(w))return;seen.add(w);const [z,f]=D(w);if(z>1&&adm(to(w)))G.set(w,f);}
 for(const w of F.keys())for(let h=1;h<=(K(w)>=2?4:C);h++){add(h+w);add(w+h);}
 F=G;
 }return {C,best,steps};
}

const want=[
 [[5,4,7,7,7,null],[null,null,5,null,null,null]],
 [[5,6,11,12,10,13],[null,null,5,12,null,null]],
 [[5,6,11,12,11,13],[null,4,5,12,null,null]]
];
for(const C of [5,6,7])for(const z of [0,1]){
 const A=audit(C,!!z);
 const ds=[3,4,5,6,7,8].map(s=>A.best[s]?.depth??null);
 if(JSON.stringify(ds)!==JSON.stringify(want[C-5][z]))throw Error("depth table");
}
const starts={"231543215":[19634039797],"231543216":[38709956797],"231543237":[26810016997],"231543327":[39467229817,63536789947,81794053027],"346234326":[4063666127,20345598227,62911860497,72431853833,76209370373],"346234327":[12637564733,13485158873,17876085713,24164666543,39932134763,64142885993,89555862323],"435123451":[3557319893,3784698473,27194200013,53207510063,88334172713]};
function isPrime(n){
 if(n%2===0)return n===2;
 for(let d=3;d*d<=n;d+=2)if(n%d===0)return false;
 return n>1;
}
for(const [word,xx] of Object.entries(starts)){
 const offsets=[0];
 for(const h of word)offsets.push(offsets.at(-1)+2*+h);
 for(const x of xx)for(let j=0;j<=offsets.at(-1);j++)
   if(isPrime(x+j)!==offsets.includes(j))throw Error("prime block");
}
const E=[0,4,10,12,22,30,36,42,46,60], P=[2,3,5,7,11,13,17,19], r=6848857;
for(let j=0;j<=60;j++)if(P.every(p=>(r+j)%p!==0)!==E.includes(j))throw Error("guard");
```

These are moving interior cones. A cold first history there is not the anchored wall of Gilbreath's conjecture.
