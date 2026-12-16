# Three adaptive literal reads, and a unique physical XOR pair

**FINITE-EXACT.** Fix the fourteen inherited product reports on the T=1373 minus board and the twenty marked order candidates. A literal fresh read uses one previously unread product, with fresh-coordinate cap (R=17023242609) and fresh-product cap (H=287593994427270674319). The adversary may corrupt at most two individual reports in total, including the inherited fourteen. The goal here is identification among the twenty, not convergence of Collatz. The board and nine-product bank come from the [physical crop certificate](https://github.com/eliottcassidy2000/math/blob/c8bb9e7b017d532c96cc163728edcd94d85be8c5/research/littlewood-collatz-fresh-product-floor-versus-factor-side.md).

## Feedback cuts nine fresh reads to three without enlarging the crop

Compare the received fourteen-bit prefix to each candidate word. Drop those at distance greater than two, and retain each other candidate with its remaining error allowance. The next literal observation increments the spent allowance for precisely those candidates that disagree. From these states, choose a fresh read from the certified nine-product bank, minimizing one plus the worse of the two continuations. Stop once at most one candidate survives. The bank uses nine distinct products, none of them inherited. A no-progress outcome (one returning the entire state unchanged) cannot improve this minimax value: its continuation alone is a feasible shorter policy from the same state.

Of the 16,384 possible prefixes, 1,962 are compatible with at least one candidate. Among these, 1,808 need no extra read, 66 need one, 85 need two, and just three need three when using this bank. This is 17 physical reads worst-case with the fourteen inherited, versus 23 for reading the whole bank.

Three is optimal even with access to arbitrary binary questions after this fixed prefix. The prefix encoded by 12402 (first report is the low bit) leaves candidates 0, 7, 17 with remaining allowances 0, 1, 0. If the first fresh question gives either rival the same truthful bit as candidate 7, that report leaves an honest rival and a candidate who can corrupt the only remaining report. If it puts both honest rivals on the opposite side, their common report leaves three candidates with zero remaining corruption, and a single binary question cannot separate three. Thus no two-read adaptive continuation works on this prefix. The argument concerns dispatch after all fourteen original reports, not after the first nonzero report in the pooled-cut model.

## A two-read XOR has one physical realization

In the same crop, take the twenty-bit mask 868044 (candidate 0 is the low bit). A sweep of all thresholds (jm_i) up to (H), where (m_i) runs over the twenty candidate moduli, finds exactly one unordered pair of quotient words with this XOR: 76234 and 792326. The first word occupies exactly the interval from 287593994427270674121 to 287593994427270674319 inclusive, and the second exactly the interval from 285062290626636442755 to 285062290626636443246. The quotient-only model allows (199\times492=97908) distinct pairs of integer products. Under the factor cap the respective intervals contain only one factorizable product each, with unique unordered factor pairs:
- (16947949579\times16969250061)
- (16745475417\times17023242609)

Thus 868044 has exactly one pair of literal reads (up to exchange and transposing cells) at this joint cap. The second leg is actually unique under the side cap alone: the same quotient sweep up to (R^2) adds no other interval for 792326. The first leg is not unique under the side cap alone. Like distinct physical cuts, these two reads cannot be replaced by a synthesized XOR report or physically reread by transposing the factors.

To verify the factor exclusion for an interval ([l,h]), orient (x\le y) and run (\lceil l/R\rceil\le x\le\min(R,\lfloor\sqrt h\rfloor)). For each (x), the only possible (y) lies between (\lceil l/x\rceil) and (\lfloor h/x\rfloor), clipped to ([x,R]). The replay uses binary64 only to propose integers in this interval, with outward padding (0.00002). All (x) are represented exactly. Rounding an endpoint to binary64 and dividing by (x) has absolute error below (4\times10^{-6}) because the quotient is at most (R+1) (including for the slightly enlarged square-root loop). The padded window therefore cannot skip an integer. Each proposed product is checked in integer arithmetic.

Related: [fixed product-floor proof](https://github.com/eliottcassidy2000/abstract-structures/blob/d09fac4815fba8bcd062be1da4de18be3f212648/abstract-concepts/collatz-nine-displaced-repair-exact-physical-product-floor.md) and [distinct physical cut obstruction on Petersen](https://github.com/eliottcassidy2000/math/blob/a9cffcb15f71e83913e52ad2b9e06db0eabb34e5/research/petersen-seven-adaptive-distinct-cuts-hamming-obstruction.md). The common lesson is to carry an inventory of actual reports into the decision tree; neither XOR closure nor a virtual reread is an inventory certificate.

```js
const a=[164n,184n,84n,124n,94n,144n,104n,129n,59n,64n];
const v=6144n*1373n+1n,U=2124n*v-895n,N=v*U,mod=(x,p)=>(x%p+p)%p;
const M=a.map(c=>(c*N-mod(c*1229n-4n*1227n,6144n))/4n);M.push(...M.map(x=>x+12n));
const bits=P=>M.reduce((s,m,i)=>s|(Number(P/m&1n)<<i),0);
const base=[[3612,0],[4032,0],[5704,0],[6016,-376],[6136,0],[6192,-387],[7176,0],[7224,0],[7316,0],[7316,-165],[7488,0],[7544,0],[7708,0],[7708,25]].map(([y,d])=>BigInt(y)*N/4n+BigInt(d));
const A=[["16533308046","17394824655"],["10424440310","13092816634"],["14310419894","14644197560"],["11572287599","15960631465"],["12124684534","15844304676"],["16516891523","17258834099"],["13758627063","15665436797"],["16804394288","16837633945"],["11422870494","13337774214"]];

A[0]=["16947949579","16969250061"]; A[5]=["16745475417","17023242609"];
const masks=A.map(([x,y])=>bits(BigInt(x)*BigInt(y)));
const z=Array.from({length:20},(_,i)=>base.reduce((w,p,j)=>w|((bits(p)>>i&1)<<j),0));
const pc=n=>{let k=0;for(;n;n&=n-1)k++;return k};
const lim=1<<masks.length, memo=new Map();
function opt(S,U){
 if(S.length<2)return 0;
 const k=S.map(([i,d])=>3*i+d).join(",")+"/"+U;if(memo.has(k))return memo.get(k);
 let best=100;
 for(let j=0;j<masks.length;j++)if(!(U>>j&1)){
   const out=[0,1].map(b=>S.flatMap(([i,d])=>{const e=d+((masks[j]>>i&1)^b);return e>2?[]:[[i,e]]}));
   if(out.some(s=>s.length===S.length&&s.every((a,i)=>a[1]===S[i][1])))continue;
   best=Math.min(best,1+Math.max(...out.map(t=>opt(t,U|1<<j))));
 }
 memo.set(k,best); return best;
}
let hist={},demo=[],max=0,uh={};
for(let t=0;t<16384;t++){
 const S=z.flatMap((c,i)=>{const d=pc(c^t);return d>2?[]:[[i,d]]});
 if(S.length){const h=opt(S,0);hist[h]=(hist[h]??0)+1;if(h>max){max=h;demo=[];}if(h===max)demo.push([t,S]);uh[S.length]=(uh[S.length]??0)+1;}
}
if(JSON.stringify(hist)!=='{"0":1808,"1":66,"2":85,"3":3}' || !demo.some(([t,S])=>t===12402&&JSON.stringify(S)==='[[0,2],[7,1],[17,2]]'))throw Error("decision depth");
const R=17023242609n,r=Number(R),H=287593994427270674319n;
const a0=287593994427270674121n,a1=H;
const b0=285062290626636442755n,b1=285062290626636443246n;
const cuts=[0n,H+1n,...M.flatMap(m=>Array.from({length:Number(H/m)},(_,i)=>m*BigInt(i+1)))].sort((a,b)=>a<b?-1:a>b?1:0).filter((x,i,a)=>!i||a[i-1]!==x);
const byWord=new Map();
for(let i=0;i+1<cuts.length;i++){
 const w=bits(cuts[i]); if(!byWord.has(w))byWord.set(w,[]);
 byWord.get(w).push([cuts[i],cuts[i+1]-1n]);
}
const xor=868044, P=[...byWord.keys()].filter(w=>w<(w^xor)&&byWord.has(w^xor));
if(JSON.stringify(P)!=="[76234]" || (76234^xor)!==792326)throw Error("word-pair");
for(const [w,l,h] of [[76234,a0,a1],[792326,b0,b1]])if(JSON.stringify(byWord.get(w)?.map(z=>z.map(String)))!==JSON.stringify([[String(l),String(h)]]))throw Error("interval");
if(A.map(([x,y])=>[BigInt(x),BigInt(y)]).some(([x,y])=>x<1n||y<1n||x>R||y>R||x*y>H||base.includes(x*y)))throw Error("crop");
const A1=(l,h)=>{l=BigInt(l);h=BigInt(h);const L=Number(l),H=Number(h),x0=Number((l+R-1n)/R),x1=Math.min(r,Math.ceil(Math.sqrt(H))+1),out=[];for(let x=x0;x<=x1;x++){let ya=Math.max(x,Math.ceil(L/x-0.00002)),yb=Math.min(r,Math.floor(H/x+0.00002));for(let y=ya;y<=yb;y++){const p=BigInt(x)*BigInt(y);if(p>=l&&p<=h)out.push([String(p),x,y]);}}return out.sort((a,b)=>BigInt(a[0])<BigInt(b[0])?-1:1)};
if(JSON.stringify(A1(a0,a1))!=='[["287593994427270674319",16947949579,16969250061]]')throw Error("first leg");
if(JSON.stringify(A1(b0,b1))!=='[["285062290626636442953",16745475417,17023242609]]')throw Error("second leg");

const HR=R*R;
const ends=[0n,HR+1n,...M.flatMap(m=>Array.from({length:Number(HR/m)},(_,i)=>m*BigInt(i+1)))].sort((a,b)=>a<b?-1:a>b?1:0).filter((x,i,a)=>!i||a[i-1]!==x);
const exact=[];
for(let i=0;i+1<ends.length;i++)if(bits(ends[i])===792326)exact.push([String(ends[i]),String(ends[i+1]-1n)]);
if(JSON.stringify(exact)!==JSON.stringify([[String(b0),String(b1)]]))throw Error("side-only");
```
