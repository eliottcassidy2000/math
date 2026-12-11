# Eleven Orevkov leading polynomials have the full symmetric Galois group

The parameters are **20, 22, 65, 74, 182, 185, 236, 667, 683, 725, 6538**, with degrees **30, 33, 98, 111, 273, 278, 354, 1001, 1025, 1088, 9807**, respectively. In every case the rational Galois group is the full symmetric group on the roots. This upgrades the recent [crossed 2/3 irreducibility calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1796976555552619); the replay independently certifies all eleven irreducibility claims. It concerns the leading polynomial only, not the [Orevkov map or Jacobian conjecture](https://hexagonmath.org/2612.00809v2).

## Two types of local certificate

For the reciprocal Gauss polynomial F, write n=3e+1, m=floor(n/2), delta=n-2m, b=1/2-m-delta, c=1/2-4e/3. The rational Galois group is unchanged by reciprocity, scaling, or the shift of F used at 2.

At 3 the unshifted Newton ordinate is t+v3(n!)-v3((n-2t)!)-v3(t!). At 2 use the shifted reciprocal calculation of [the first crossed certificate](https://app.slack.com/archives/C0CR5PHT4LR/p1796976495644569). Downward from the leading coefficient of F(1+x), the relative ordinate is t+v2(binomial(m,t))+sum_(s<t) v2(D+3s), with D=(e+3)/2 for odd e and (e+6)/2 for even e. This yields both hulls by exact integer arithmetic. A horizontal segment of width w and reduced denominator d can contribute only a multiple of d between 0 and w to any local factor degree. The lists allowed by the two hulls meet only in 0 and m in the eleven cases. Thus the Galois action is transitive.

At large odd p, the [tame single-cycle result](https://github.com/eliottcassidy2000/math/commit/b4dcef1cf913cde3250bb0a052ece25f762844cc) also works for e congruent to 1 mod 3, with the corrected progression p = 8e+3 mod 6. In detail, take p=8e+3-6h>5e prime, h>=2. The numerator factors of a_j are units since n,2m<p. Among the denominator factors 3-8e+6j exactly one has valuation one, at -p. Also F(1)=(c-b)_m/(c)_m, and the numerator progression e+3+3delta+6j is even, positive and at most 10e<2p, so it never vanishes modulo p. The p-adic argument therefore has the same two reductions: the unit-root reduction is squarefree by the Gauss differential equation (nonzero and not 1), and the other chart after z=p^(1/h)u reduces to 1+Au^h. Inertia gives a pure h-cycle. Here h<p so the cycle is tame.

## From transitive to primitive

Suppose there is a nontrivial block system of block size B. A pure h-cycle either lies within a fixed block, requiring B>=h, or moves whole blocks, requiring B|h. The latter follows because the support of a pure cycle is one orbit and the union of moved blocks is a nonempty invariant subset of that support. This knocks out all but very few divisors of m.

For a residual two- or three-block system, restrict a local decomposition group at 2 or 3. If its action on the blocks were transitive, every root orbit would have size divisible by the number of blocks: each map from an orbit onto the blocks has equal fibers. One Newton segment whose horizontal width is not divisible by that number guarantees an indivisible orbit. Hence the local block action is intransitive and, with two or three blocks, fixes a block. That fixed block would be a union of local root orbits and would therefore have an allowed local degree B. The replay checks that in every residual case this is impossible.

For e=725, one can use the prime 349-cycle from p=3709 to eliminate every possible size except 544. The six 3-adic orbit slots have odd widths, so a two-block action fixes the blocks. But 544 is 1 mod 3 and the admissible 3-adic degrees are 0 or 2 mod 3. For e=6538, the prime 3253-cycle from p=32789 leaves only size 3269, which would give three blocks. The 2-adic orbit widths are 8,64,512,1024,8192,7. The local action must fix a block, and none of its degree sums is 5 mod 8, unlike 3269.

Finally, each primitive action contains a pure prime cycle fixing at least three roots, so [Jordan's theorem](https://www.cambridge.org/core/journals/bulletin-of-the-australian-mathematical-society/article/primitive-permutation-groups-containing-a-cycle/BBF3021D8434AD2C0BB0D3D6CE637008) gives the alternating group. Each also contains a pure even-length cycle from the same tame-prime list, an odd permutation. Thus the group is symmetric.

## Exact replay

The table lists the first eligible Jordan and even cycles found, and each remaining block size with the local prime that excludes it.

```js

const P=x=>{if(x<2)return false;for(let p=2;p*p<=x;p++)if(x%p===0)return false;return true;};
const input=[20,22,65,74,182,185,236,667,683,725,6538];
function v(n,p){let a=0;for(;n%p===0;n/=p)a++;return a;}
function vf(n,p){let z=0;while(n>=p){n=Math.floor(n/p);z+=n;}return z;}
function h(e,p){
 const n=3*e+1,m=Math.floor(n/2),D=(e+(e%2?3:6))/2,H=[];let A=0;
 for(let t=0;t<=m;t++){
   if(t)A+=v(D+3*(t-1),2);
   const y=p===2?t+vf(m,2)-vf(t,2)-vf(m-t,2)+A:
     t+vf(n,3)-vf(n-2*t,3)-vf(t,3);
   while(H.length>1){
    const [x,u]=H.at(-2),[z,w]=H.at(-1);
    if((w-u)*(t-z)<(y-w)*(z-x))break;
    H.pop();
   }
   H.push([t,y]);
 }
 return H.slice(1).map(([x,y],i)=>[x-H[i][0],y-H[i][1]]);
}
function den(a,b){let [x,y]=[a,Math.abs(b)];while(y)[x,y]=[y,x%y];return a/x;}
function degrees(H){
 let f=new Set([0]);
 for(const [a,b] of H){const z=den(a,b),g=new Set();
   for(const w of f)for(let j=0;j<=a;j+=z)g.add(w+j);
   f=g;
 }
 return f;
}
const report=[];
for(const e of input){
 const m=Math.floor((3*e+1)/2),H=[h(e,2),h(e,3)],D=H.map(degrees),C=[];
 if([...D[0]].some(d=>d>0&&d<m&&D[1].has(d)))throw Error("cross"+e);
 for(let k=2;8*e+3-6*k>5*e;k++)if(P(8*e+3-6*k))C.push(k);
 const j=C.find(k=>P(k)&&k<=m-3),odd=C.find(k=>k%2===0);
 let local=[];
 for(let b=2;b<m;b++)if(m%b===0&&!C.some(k=>k>b&&k%b)){
   const k=m/b;
   const p=H.findIndex((L,i)=>L.some(([width])=>width%k)&&!D[i].has(b));
   if(k>3||p<0)throw Error("blocks"+[e,b,k,p]);local.push([b,p+2]);
 }
 if(j===undefined||odd===undefined)throw Error("Jordan"+e);
 report.push({e,m,j,odd,local,l:C.at(-1)});
}
if(String(report.map(r=>r.m))!=="30,33,98,111,273,278,354,1001,1025,1088,9807")throw Error("table");
console.log(JSON.stringify(report));
```
