# Crossed prime filtrations and the cyclic simplex census at 45 and 63

Extend the [prime-power shell test](https://github.com/eliottcassidy2000/math/blob/36c59359df7f61ad4afaf8725410b395a05bf90b/research/circulant-prime-power-metric-fibers-parity-shell-graph.md) and [squarefree two-prime classification](https://github.com/eliottcassidy2000/math/blob/47200404a505c798ce4eefedfaa346a6cb41813f/research/ramanujan-cyclic-two-prime-simplex-metric-exact-fibers.md). When multiple prime factors occur, the physical flips are still recovered modulo two, but by a subset transform rather than a single packet read. This gives an exact finite test and the complete mixed-prime censuses at 45 and 63.

## The parity mask is a Boolean subset transform

Write n=∏p_j^e_j odd and use CRT coordinates. At a point x let α_j=0 if its jth coordinate is zero, and α_j=k when that coordinate has valuation k−1, 1≤k≤e_j. Frequency packets are indexed by tuples β (conductor ∏p_j^β_j). The local projector is the full average if β_j=0, and otherwise the difference of averaging modulo p_j^β_j and modulo p_j^(β_j−1). The total projector P_β is the tensor product.

The odd sign chart f satisfies f≡1+δ₀ mod 2. On a nontrivial packet only δ₀ contributes to its parity. The local projector of δ₀ mod 2 is all ones if β_j=0 and the indicator of α_j=β_j otherwise. Thus every nontrivial packet is **nonzero** on every unit chart. As in the [cyclic metric theorem](https://github.com/eliottcassidy2000/math/blob/4d4698222610e6ce35fce7481c81f806a3ac7833/research/circulant-tournament-simplex-metric-rigidity-prime-and-prime-square.md), equality of the squared cyclic matrices permits independent candidate changes of signs of cyclotomic frequency packets. If s_β is the chosen Fourier flip bit and h=Σ_β s_β P_β f, then the new chart f−2h is a sign chart iff h(x)∈{0,f(x)}. Reducing modulo 2 determines its only possible physical flip mask:

    m(α) = XOR over β_j in {0,α_j} for every j of s_β, with s₀=0.

If α_j=0 include it only once. Applying the transform again cancels each proper subset an even number of times, so it is invertible. In particular one raw sign per nonzero CRT valuation cell is always sufficient to read the chart within a labelled metric fiber. To test an individual Fourier mask, verify h=m f over the rationals. The mask fixes the only candidate, not its validity. This is the crossed-filtration version of the archive's [two-axis Frobenius distinction](https://github.com/eliottcassidy2000/math/blob/cbb51e9e815d6635bcf4713171753caaec0b5353/05-knowledge/results/absolute_ghost_two_prime_global_budget_all_characteristics_20261210.md).

## Exact enumeration without scanning all 2^((n−1)/2) charts

Let E_u average in residue classes modulo u. For conductor d, P_d=Σ_(u|d) μ(d/u) E_u by divisor inversion. Multiplying by n makes each average row an integer congruence sum weighted by u. Retain the independent half-axis signs and use oddness to reconstruct the rest. For each mask, parity gives m and the check h=m f becomes an integer homogeneous matrix test on the half-axis signs.

Fix f(1)=+1 and use only flip masks leaving the largest conductor unflipped. The first condition selects one input per converse pair; the second gives one candidate mask per pair of converse outputs. These do not lose any classes because the largest packet is nonzero. Split the remaining sign bits in half, encode each column by its vector of entries in base 2^16, and join subset sums to solve the homogeneous check exactly. The code checks that every possible coordinate difference has magnitude less than the base, so base packing introduces no collisions. An input with r passing masks, including the identity, lies in a 2r-chart fiber; there are r normalized inputs in that fiber.

| Order | Two-chart fibers | Four-chart fibers | Eight-chart fibers |
|---:|---:|---:|---:|
| 15 | 56 | 4 | 0 |
| 45 | 2,079,768 | 8,620 | 36 |
| 63 | 1,072,515,312 | 612,488 | 384 |

One 45-chart with eight aliases has forward differences 1,2,3,5,6,8,11,14,15,17,18,20,21,23,26,29,32,33,35,36,38,41. Its independent packet blocks are {3}, {5,15}, {9,45}. The census does not assert an eight-chart upper bound at arbitrary p²q, nor does the mask formula assert closure of legal masks under composition at every mixed order.

## Replay

~~~js
function count(n){
const m=(n-1)>>1,ds=Array.from({length:n},(_,i)=>i+1).filter(k=>n%k===0).slice(1);
const mu=x=>{let c=0;for(let p=2;p*p<=x;p++)if(x%p===0){c++;x/=p;if(x%p===0)return 0;}if(x>1)c++;return c%2?-1:1;};
const mod=(x,d)=>(x%d+d)%d;
const P=ds.map(d=>Array.from({length:m},(_,x)=>Array.from({length:m},(_,y)=>{x++;y++;let z=0;for(let u=1;u<=d;u++)if(d%u===0)z+=mu(d/u)*u*(Number(mod(x-y,u)===0)-Number(mod(x+y,u)===0));x--;y--;return z;})));
const w=new Map(), kinds={};let ex=null;
const maskEnd=1<<(ds.length-1);
for(let S=1;S<maskEnd;S++){
 const J=Array.from({length:ds.length},(_,i)=>i).filter(i=>S>>i&1);
 const C=Array.from({length:m},(_,x)=>Array.from({length:m},(_,y)=>J.reduce((a,i)=>a+P[i][x][y],0)));
 for(let x=0;x<m;x++){const mark=(C[x].reduce((s,a)=>s+a,0)&1);if(mark)C[x][x]-=n;}
 if(C.some(r=>r.reduce((s,v)=>s+Math.abs(v),0)>30000))throw Error("base");
 const V=Array.from({length:m},(_,y)=>C.reduceRight((s,r)=>(s<<16n)+BigInt(r[y]),0n));
 const a=V.slice(1,1+(m>>1)),b=V.slice(1+(m>>1)),half=V.reduce((s,x)=>s+x,0n)-2n*V[0];
 if(half%2n)continue;const goal=half/2n;
 const A=new Map(), VA=[0n],VB=[0n];
 for(let i=1;i<(1<<a.length);i++){const bit=i&-i;VA[i]=VA[i^bit]+a[31-Math.clz32(bit)];}
 for(let i=0;i<VA.length;i++){const v=VA[i];if(!A.has(v))A.set(v,[]);A.get(v).push(i);}
 for(let i=1;i<(1<<b.length);i++){const bit=i&-i;VB[i]=VB[i^bit]+b[31-Math.clz32(bit)];}
 let k=0;for(let j=0;j<VB.length;j++){const Z=A.get(goal-VB[j]);if(!Z)continue;for(const i of Z){const key=i+j*(1<<a.length);if(!w.has(key))w.set(key,[0]);w.get(key).push(S);k++;}}
 if(k)kinds[S]=k;
}
const hist={};let bad=0,largest=0;
for(const [key,H] of w){hist[H.length]=(hist[H.length]??0)+1;if(H.length>largest){largest=H.length;ex={key,H};}if(H.some(s=>H.some(t=>!H.includes(s^t))))bad++;}
const f={2:Number(2n**BigInt(m-1))-w.size};for(const [h,c] of Object.entries(hist))f[2*h]=c/h;
return {n,ds,kinds,hist,f,bad,ex};
}
for(const n of [15,45,63])console.log(count(n).f);
~~~
