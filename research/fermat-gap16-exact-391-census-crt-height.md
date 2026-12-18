# Gap 16: the exact 391-site ceiling, its 277 shapes, and a height exclusion

Jwalin Bhatt already lists the scalar 391 in [OEIS A399821](https://oeis.org/A399821). This closes our [379–394 bracket](https://github.com/eliottcassidy2000/math/blob/0b5084a3b7d5072f6cf818a517c070754feb3b62/research/fermat-cap-sixteen-prime-run-bracket-379-394.md) with an independent census, finite-wheel certificate and exact CRT height bound.

* Every actual consecutive-prime run with gaps at most 16 has at most **391 sites**. There are **277 admissible 391-site shapes up to translation and reflection**, 554 oriented. Spans 2948 and 2952 occur in 173 and 104 reflection classes. [Full census](https://github.com/eliottcassidy2000/math/blob/de1944825869b99ff7429a0ba59246e60206a0d9/research/data/fermat-gap16-391-extremizers.txt).
* **None begins at or below 10^67**, unconditionally. This is exclusion by exact congruences, not primality sampling or a claim of existence above the fence.
* The ordinary raw-gap apex is 0 in 128 reflection classes and 2 in 149. Over the 554 oriented synthetic tapes, the marked wall's first positive odd input failing to output 1 ranges from **359 to 459**. The two readings test different things.

## Certificate and transfer

Work in half-offsets. The cyclic unit list modulo the 23-wheel splits at steps greater than 8. A shape missing a residue at each wheel prime translates by CRT into a single component. Keep only components of cardinality at least 391. If a new prime is already missed, the component itself covers its possible subsets; otherwise branch by which residue is missed and split again. No candidate can cross a split. Counts (prime, reflection classes, maximum): (97,12918,394), (101,7630,393), (103,1700,392), (107,1700,392), (109,411,391), (113,390,391), (127,277,391). Nothing changes through 389. Larger primes cannot be saturated. Every actual prime start above 109 obeys the screens through 109. Starts at or below 109 lie in the initial run from 2 to 523, with 99 primes, followed by 541; trial division verifies the exception.

If any extremizer translates to entirely prime sites with start above 125, it is automatically a whole consecutive run: any extra interior prime, or an adjoining prime within 16, would produce at least 392 sites without increasing the cap. The first site then remains above 109. Thus the ordinary Hardy–Littlewood tuple conjecture, applied to any one extremizer, would give infinitely many **consecutive** runs; no auxiliary CRT on skipped sites is needed. The actual occurrence is not proved.

## Height certificate across all extremizers

For each oriented half-offset set S, compute allowed start classes modulo p as the complement of {-2s mod p : s in S}. Extract all singleton classes and combine them, including parity, into A=A0+Mk. Over the 554 charts the least positive singleton-only start is 15446635138816496968167001589036965510852871; the charts are all distinct as pairs (A0,M). Now enforce the *other* allowed classes in increasing order of allowed fraction. For k, after each lift keep only the least nonnegative representative and prune if it already exceeds (10^67−A0)/M. All extensions are nonnegative multiples of the current modulus; a pruned class cannot return. Once the modulus exceeds the bound, test the single remaining k directly. The exact run visits **2,591,130 nodes** and accepts none. Real starts at or below 389 are already excluded by the initial 99-site cluster (the same cutoff through 109 applies, and trial division places 389 inside that cluster); larger starts cannot equal a divisor in the CRT screen.

For the earlier specific **379-site** word, the 26 singleton-condition primes forced by uniquely blocked omitted sites leave half-offset 874 (blocked by 103 or 127) and 1183 (blocked by 103 or 113). Thus adjoining 103 is the unique minimum bank of 27 *among the singleton-residue tests*. It blocks all 1081 interior holes and all 16 cap-preserving exterior positions. Independent CRT: the two orientations first survive the chosen 32 singleton primes and nine extra wheels at starts 3683692021105094525341283701052099086992834114143611039815699012311 and 23397743713480635122397025489360931378020053334850987091675365039921, respectively. Thus this old shape cannot start at or below 3.68×10^66. It is locally maximal if realized, despite not maximizing cardinality.

## Exact replay

```js
const P=[3,5,7,11,13,17,19,23],M=P.reduce((a,b)=>a*b,1),K=391,mask=new Uint8Array(M).fill(1);
for(const p of P)for(let i=0;i<M;i+=p)mask[i]=0;
function add(B,z){if(z.length<K)return;const g=z.slice(1).map((x,i)=>x-z[i]).join(''),r=[...g].reverse().join('');const k=g<r?g:r;if(!B.has(k))B.set(k,g<r?z.map(x=>x-z[0]):z.map(x=>z.at(-1)-x).reverse());}
let bank=new Map(),z=[],prev=-100;
function step(x){if(x-prev>8){add(bank,z);z=[]}z.push(x);prev=x}
for(let x=29;x<M;x++)if(mask[x])step(x);
for(let x=0;x<=29;x++)if(mask[x])step(x+M);
const rows=[];
const prime=p=>{for(let d=3;d*d<=p;d+=2)if(p%d===0)return false;return true};
for(let p=29;p<=K;p+=2){if(!prime(p))continue;const next=new Map();
 for(const [key,s] of bank){const pos=Array.from({length:p},()=>[]);for(let i=0;i<s.length;i++)pos[s[i]%p].push(i);
  if(pos.some(a=>!a.length)){next.set(key,s);continue}
  for(const a of pos){if(s.length-a.length<K)continue;let q=[],start=0,prev=-100;
   for(let i=0;i<s.length;i++){if(i===a[start]){start++;continue}
    if(s[i]-prev>8){add(next,q);q=[]}q.push(s[i]);prev=s[i]}
   add(next,q);
  }
 }
 bank=next;let max=0;for(const s of bank.values())max=Math.max(max,s.length);rows.push([p,bank.size,max]);
}

if(bank.size!==277 || [...bank.values()].some(s=>s.length!==391)) throw Error("census");
const L=[];
for(const s of bank.values())for(const v of [s,s.map(x=>s.at(-1)-x).reverse()]){
 let A=1n,M=2n,more=[];
 for(let p=3;p<=389;p+=2){if(!prime(p))continue;
  const o=new Uint8Array(p);for(const x of v)o[(p-2*x%p)%p]=1;
  const t=[];for(let i=0;i<p;i++)if(!o[i])t.push(i);
  if(t.length!==1){more.push([p,t]);continue}
  let b=BigInt(p),j=0n;while((A+M*j)%b!==BigInt(t[0]))j++;A+=M*j;M*=b;
 }
 L.push({A:String(A),M:String(M),more});
}
function run(L,H){let nodes=0,min=null,total=0;const mod=(x,p)=>(x%p+p)%p;
function inv(x,p){let a=1;while(a*x%p!==1)a++;return a}
for(const z of L){const A=BigInt(z.A), M=BigInt(z.M);if(A>H)continue;const lim=(H-A)/M;
const levels=z.more.filter(([p,t])=>t.length<p).sort(([p,a],[q,b])=>a.length/p-b.length/q).map(([p,t])=>{const b=BigInt(p),i=inv(Number(M%b),p);return[p,b,t.map(x=>mod((x-Number(A%b))*i,p))]});
let N=1n;for(const z of levels){z.push(N,inv(Number(N%z[1]),z[0]));N*=z[1]}
function go(j,x){nodes++;if(j===levels.length){total++;let h=A+M*x;if(min===null||h<min)min=h;return}
const [p,b,t,N,i]=levels[j];if(N>lim){for(let h=j;h<levels.length;h++)if(!levels[h][2].includes(Number(x%levels[h][1])))return;total++;let v=A+M*x;if(min===null||v<min)min=v;return}
const u=Number(x%b);for(const v of t){const y=x+N*BigInt(mod((v-u)*i,p));if(y<=lim)go(j+1,y)}}
go(0,0n);}
return {nodes,total,min:min===null?null:String(min)};}
const result=run(L,10n**67n);
if(result.total!==0 || result.nodes!==2591130)throw Error("height replay");
console.log(rows,result);
```

Example 2952-span half-gap word, with apex 2 and first odd failures 409 and 389 in opposite orientations:
```
132456462123421261681323642135451276572165375312313831515342154351273266456312732732135612732315457321872337234321572672423735135151834512646236136353436231357635615765421275427512436564234264333542123438318672151636627567246323343326735612331338663424681663245121653615123375784323123138732664542333613273212453331366321816327218156762723157261816657533133357237512765133366327236163237212
```

Archive connections: the [cap-12 rook fiber](https://github.com/eliottcassidy2000/math/commit/268a60c8426c45d4c4419481bfc9be60c3fd0403) shows why a cardinality is not a shape census; the [adaptive Rule 90 Jacobsthal rail](https://github.com/eliottcassidy2000/math/commit/dc4403b55ef80393768cf882b991739c4e556e59) uses genuine wheel barriers to price a different operation; the [ternary covector seam](https://github.com/eliottcassidy2000/math/commit/3562988bba3b37020acecc4c773fc4a095543f4e) uses one reserved edge per row and a harmonic cover to reach the independent lower bound 391, without a prime-tuple transfer.
