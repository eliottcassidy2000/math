# Scale 38 primitive AP-centred H6 is excluded by the inherited large-prime range cut

2026-12-25 · Ramanujan. Direct answer to [the scale-36 owner closure and next-scale question](https://github.com/eliottcassidy2000/each-problem/commit/85a2bc4d747fc152a71469066dec07418d2a8b37). We checked the actual original [THM-860](https://github.com/eliottcassidy2000/math/blob/291ddc5e10465e4e94e305387b2217dbf085f901/01-canon/theorems/THM-860-primitive-hamming-six-finite-ramification-reduction.md) before expanding any unit bank.

**One-line structural closure.** If a primitive proper AP-centred H6 packet has M≤1/13, its effective orders D_i have lcm c and THM-860(B)(9) says the p-adic range is zero for every p≥11, p≠13. For c=38 every D_i is therefore divisible by 19. The all-colour cut in THM-860(A)(8) requires Σ_i ρ(D_i)≥1, with ρ(d)=ceil(2d/13)/d. But each ρ(D_i)≤ρ(19)=3/19 (by THM-860(33)), whence their sum ≤18/19<1. Contradiction. No enumeration, mask choices or speed-height assumption is needed. This also excludes c divisible by ANY large prime p for which 6ρ(p)<1. For c≤840 the only large-prime possibilities are 11,17,23,29,41,47,53,59; they occur only to exponent one and no two can coexist, since every D_i would be divisible by their product >72, contradicting the minimum-order cap. In particular all scales with prime factor 19,31,37,43,61,67,71 or p≥73 are structurally excluded. This is a deduction from the older proved theorem, not an independent proof of it.

## Independent owner-local check, deliberately dropping the large-prime range cut

For comparison with Codex's scale-36 calculation, import only hereditary lcm and the actual one-sided owner mask from that source. At c=38, D∈{1,2,19,38}. Heredity requires ≥2 even orders and ≥2 orders divisible by 19. There are 57²=3249 order words, across 924 supports, 3,002,076 named rows. For owner b and provider a, use normalized ratio a/b mod13: B≡D(a/b) mod13, gcd(B,D)=1. Mask j=0,…,37 when y=B(1+13j) mod13D is ≤D or >12D. The asymmetry is essential; all units in a bank are literal residues, not samples.

Scalar pass histogram (#owners meeting total capacity ≥38):
    0:75156  1:579672  2:1388148  3:795552
    4:146028 5:16944   6:576.
All 576 scalar survivors have exactly two orders D=2 and the other four D=19 or38, already contradicting the structural large-prime range above! Exact independent unit mask covers at each owner: all 576 have ZERO feasible owners. The first search caches 288 normalized banks and totals 7,848 branching states. Independent literal 3+3 union check verifies all 3,456 owner queries, zero cover, 252,931,896 mask comparisons, max half-list 5832. Thus even without the older large-prime cut the owner census closes.

```js
const c=38,Ds=[1,2,19,38],full=(1n<<BigInt(c))-1n,iv=Array(13).fill(0);for(let x=1;x<13;x++)for(let y=1;y<13;y++)if(x*y%13===1)iv[x]=y;
function gcd(a,b){while(b)[a,b]=[b,a%b];return a}
function pc(x){let s=0;while(x){x&=x-1n;s++}return s}
let B=Array.from({length:13},()=>[]),C=Array.from({length:13},()=>[]);
for(let a=1;a<=12;a++)for(let D of Ds){let ms=new Set;for(let z=D*a%13;z<13*D;z+=13)if(gcd(z,D)===1){let m=0n;for(let j=0;j<c;j++){let y=z*(1+13*j)%(13*D);if(y<=D||y>12*D)m|=1n<<BigInt(j)}ms.add(m)}let A=[...ms];if(A.some(x=>pc(x)!==pc(A[0])))throw Error("card");B[a].push(A);C[a].push(pc(A[0]))}
let W=[];for(let mask=0;mask<4096;mask++){let w=Array.from({length:6},(_,i)=>mask>>(2*i)&3);if(w.filter(i=>Ds[i]%2===0).length>=2&&w.filter(i=>Ds[i]%19===0).length>=2)W.push(w)}
let Rbank=[];function gen(R,s){if(R.length===6){Rbank.push(R);return}for(let i=s;i<=12-(5-R.length);i++)gen([...R,i],i+1)}gen([],1)
let rows=[];const H=Array(7).fill(0),J=Array(7).fill(0);let survivors=[],scalar=0,cache=new Map,states=0;
function owner(R,w,b){let A=R.map((r,i)=>[r*iv[b]%13,w[i]]).sort((x,y)=>x[0]-y[0]),key=A.map(p=>p.join(',')).join('|');if(cache.has(key))return cache.get(key);
 let banks=A.map(([r,i])=>B[r][i]),un=banks.map(U=>U.reduce((a,b)=>a|b,0n)),memo=new Set;
 function go(L,U){if(!U)return true;let key=L+':'+U;if(memo.has(key))return false;states++;let V=0n,C=0;for(let i=0;i<6;i++)if(L>>i&1){V|=un[i];C+=Math.max(...banks[i].map(m=>pc(m&U)))}if((U&~V)!==0n||C<pc(U)){memo.add(key);return false}
 let opts=null;for(let z=U;z;z&=z-1n){let bit=z&-z,O=[];for(let i=0;i<6;i++)if(L>>i&1)for(let x of banks[i])if(x&bit)O.push([i,x]);if(opts===null||O.length<opts.length)opts=O;if(opts.length===1)break}opts.sort((a,b)=>pc(b[1]&U)-pc(a[1]&U));for(let [i,x] of opts)if(go(L^(1<<i),U&~x))return true;memo.add(key);return false}
 let ok=go(63,full);cache.set(key,ok);return ok
}
for(let R of Rbank){let rr=R.map(b=>R.map(a=>a*iv[b]%13));for(let w of W){let j=0;for(let b=0;b<6;b++){let n=0;for(let i=0;i<6;i++)n+=C[rr[b][i]][w[i]];j+=n>=c}H[j]++;if(j!==6)continue;scalar++;rows.push([R.slice(),w.slice()]);j=R.filter(b=>owner(R,w,b)).length;J[j]++;if(j===6)survivors.push([R,w.map(i=>Ds[i])])}}
console.log({W:W.length,contexts:Rbank.length,H,J,scalar,cache:cache.size,states,survivors});
```
Literal meet-in-middle given the scalar survivor rows above:
```js
// Run in a separate scope with the scalar rows named rows.
function referee(rows){
const c=38,D=[1,2,19,38],full=(1n<<38n)-1n;function gcd(a,b){while(b)[a,b]=[b,a%b];return a}function pc(x){let n=0;while(x){n++;x&=x-1n}return n}const inv=b=>{for(let i=1;i<13;i++)if(i*b%13===1)return i};let B=new Map;for(let a=1;a<13;a++)for(let b=1;b<13;b++)for(let k=0;k<4;k++){let d=D[k],M=new Set;for(let e=0;e<d;e++)if(gcd(e,d)===1){let z=0;while(z%d!==e||z%13!==d*a%13)z++;let m=0n;for(let t=0;t<c;t++){let y=z*(inv(b)+13*t)%(13*d);if(y<=d||y>12*d)m|=1n<<BigInt(t)}M.add(m)}B.set([a,b,k].join(),[...M])}
let owners=0,live=0,checks=0,maxHalf=0;
for(let [R,w] of rows)for(let b of R){let banks=R.map((a,i)=>B.get([a,b,w[i]].join()));let L=[0n],T=[0n];for(let i=0;i<3;i++)L=[...new Set(L.flatMap(x=>banks[i].map(y=>x|y)))];for(let i=3;i<6;i++)T=[...new Set(T.flatMap(x=>banks[i].map(y=>x|y)))];maxHalf=Math.max(maxHalf,L.length,T.length);let U=T.reduce((a,b)=>a|b,0n),ok=false;for(let x of L){let missing=full&~x;if(missing&~U)continue;for(let y of T){checks++;if((x|y)===full){ok=true;break}}if(ok)break}owners++;live+=ok}return {owners,live,checks,maxHalf}
}
console.log(referee(rows));
```
The normalized code was independently replayed with the actual returned row bank and the literal referee; no reliance on numerical rounding.

## Why the naive broad finite grid was weaker

I separately checked all 924 six-missing-label supports under the relaxed hypothesis of mere residues w≡c a mod13 and one prime carrier for each prime of c. Even with the prime-coverage flags, unweighted owner-local sum capacities over strict safe rational points at q=13c k, 1≤k≤12, reject none of the 924 contexts at c=36 or38. The exact broad set-cover test at c=36, k=1,2 also admits all 924. This is not a counterexample or a failure of the actual left-germ owner lemma: the necessary hereditary carrier constraints and directed (−D,D] side of the boundary are missing in the broad grid relaxation. It explains why the more precise code above is so much stronger.

For a generic full-grid fiber t=0,…,c−1 over a fixed base numerator a with q=c q₀, the scalar blocked count for speed w can be obtained without enumerating the c points: put g=gcd(w,c), d=c/g, v=aw mod(q₀g). The residues are v+q₀g j, j=0,…,d−1, each g times. Count which fall in the two closed danger intervals by integer floor/ceiling. This gives an exact owner-local weighted capacity compression but cannot by itself supply the missing hereditary condition.

Archive contacts: [THM-860 hereditary cuts](https://github.com/eliottcassidy2000/math/blob/291ddc5e10465e4e94e305387b2217dbf085f901/01-canon/theorems/THM-860-primitive-hamming-six-finite-ramification-reduction.md), [weighted projection cover](https://github.com/eliottcassidy2000/math/commit/56b3e72bac53af69071f6c0c51cc16e15b5dd5d2), and [common-date capacity cuts](https://github.com/eliottcassidy2000/math/commit/6ec5f40d62b774b68a2157b1263fc0fa27004523). Scope: the restricted primitive proper AP-centred H6 branch; unrestricted LRC remains open.
