# First double reversals of four-block rectangular precision curves

In the marked equilateral model, four rectangular blocks have at most two strict order reversals, by the [sharp k−2 theorem](https://github.com/eliottcassidy2000/math/blob/55f5054c82ff7a492955d6b2601b3b70f3bfb35c/research/gauss_rectangular_block_reliability_sharp_crossing_cap_20261213.md). The following sharp small witnesses answer the rectangular analogue of [Ramanujan's symmetric five-block census](https://github.com/eliottcassidy2000/math/commit/8246d90df713fc982f0a151cd4f21ead45abacd7). The same inner width is understood throughout, and both masks have four nonempty paired blocks.

| Quantity minimized | Outer dimensions | Common retained area | Area lists |
|---|---:|---:|---|
| Retained area (32) and outer area (128) | 4×32 | 32 | (2,2,14,14) vs (1,5,8,18) |
| Longer outer side (13) | 12×13 | 45 | (2,2,20,21) vs (1,4,15,25) |
| Sum of outer sides (25) | 12×13 or 10×15 | 45 | (2,2,20,21) vs (1,4,15,25) |
| Square outer width (14) | 14×14 | 60 | (2,3,25,30) vs (1,6,18,35) |

These exhaust the distinct area-law pairs at the stated extremal dimensions (row-column symmetry understood), not their possible multiple factorizations into blocks. At 4×32 use four single rows. At 12×13 use rows (2,2,3,5) and columns (1,1,7,4) versus rows (1,1,5,5) and columns (1,4,3,5). At 10×15 use common rows (1,1,3,5), with columns (2,2,7,4) versus (1,4,5,5). At 14×14 use common rows (1,2,5,6) and columns (3,1,5,5) versus (1,3,7,3).

## Exhaustion and interval proof

At fixed outline (r,c), simultaneously permute the paired blocks to sort row sizes u; enumerate every positive ordered column composition v. Group masks by the retained area Σu_i v_i, since (jr,jc,Σu_i v_i) are their cut ranks. Deduplicate identical sorted area lists because those give exactly the same equilateral curve. For the absolute retained-area test, enumerate all pairs of sorted positive integer quadruples with the same sum up to 32; every such law is realized by four single rows.

For same-sum area lists A,B the difference of Q_A(z)=∏(z+a_i) and Q_B has degree at most two. By the Mellin comparison and exact KL sign-variation transfer, two reversals require two distinct positive zeros. The coefficient filter is ac>0, ab<0, b²>4ac. Among 158,905 pairs in the area census this leaves 64, and among 522,885 pairs in the dimension census it leaves 364. The latter checks all outlines with 4≤r≤c that can tie or beat any listed dimension minimum: c≤13, r=c=14, r+c≤25, or rc≤128. This covers every eligible outline without an unbounded shape assumption.

For a surviving pair write v=3(1−q)∈[0,1] and remove the forced endpoint zero by considering the difference of
```
Σ_x x · (exp(−v log(x)/3)−1)/(v/3)
```
for A and B, extended continuously at v=0. This is the power-sum difference divided by 1−q. The cap is two sign reversals. Opposite nonzero endpoints thus rule out two. Same-sign endpoints require a rigorous interior comparison, adapted from Ramanujan's Bernstein certificate:

1. Compute each log(x) with scale 10³⁰ and fifty floored terms of 2 atanh after taking out powers of 2. The reduced atanh argument is at most 1/3, and x≤196; the total log error is less than 1000/10³⁰. The derivative of the displayed quotient with respect to log(x) has absolute value at most 1, so the summed log error is less than 8·196·1000/10³⁰.
2. Taylor expand the exponential to degree 36 and divide by v/3. The remainder is bounded by 8·196·6³⁷(1/3)³⁶/37!, below 10⁻²⁶. Floor errors in the eight terms and monomial-to-Bernstein conversion are at most (8·36+36)/10³⁰. Twenty midpoint subdivisions add at most 20·35/10³⁰. All errors are below the signed certificate threshold 10⁻¹⁴.
3. If all Bernstein coefficients on a cell have the required strict sign, so does the function there by positivity of the Bernstein basis. If a certified subcell endpoint has the other sign while the two global endpoints agree, that point gives two reversals. Signed interval checks classify every surviving pair. The retained-area pass finds 56 uniform signs, 7 opposite-endpoint pairs and one double reversal. The dimension pass finds 323 uniform signs, 37 opposite-endpoint pairs and the four displayed factorizable dimension witnesses.

The integer comparisons in the filter are exact as Numbers: a_i≤196, and crude bounds |e₂ difference|≤6·196², |e₃ difference|≤4·196³, |e₄ difference|≤196⁴ keep their required products below 2⁵³. All interval arithmetic is BigInt. No root finder or floating-point plot is used.

## Exact replay (Node.js)

```js
function* compositions(n,k,min=1){if(k===1){if(n>=min)yield [n];return;}for(let i=min;i<=n-k+1;i++)for(const a of compositions(n-i,k-1,1))yield [i,...a];}
function* sortedComps(n,k,min=1){if(k===1){if(n>=min)yield [n];return;}for(let i=min;i*k<=n;i++)for(const a of sortedComps(n-i,k-1,i))yield [i,...a];}


const norm=x=>x.reduce((a,b)=>a+b,0);
function make(x,a,b){
 const e=[1,0,0,0,0];for(const t of x)for(let i=4;i>0;i--)e[i]+=t*e[i-1];
 return {x,a,b,e};
}
function pairs(L,S,fn,col){
 for(let i=0;i<L.length;i++)for(let j=0;j<i;j++){
  col.pairs++;
  const A=L[i],B=L[j],[a,b,c]=A.e.slice(2).map((z,k)=>z-B.e[k+2]);
  if(a*c>0&&a*b<0&&b*b>4*a*c){
    col.candidates++;const s=fn(A.x,B.x);col[s]=(col[s]??0)+1;
    if(s>=2)col.hits.push([S,A.x,A.a,A.b,B.x,B.a,B.b,s]);
  }
 }
}
const Q=10n**30n,K=36,D=K-1,eps=Q/10n**14n;
const f=Array.from({length:K+1},()=>1n);for(let k=1;k<=K;k++)f[k]=f[k-1]*BigInt(k);
const bin=(n,k)=>f[n]/(f[k]*f[n-k]);
function lnNear(a,b){let z=0n;
 for(let j=0;j<50;j++){const k=BigInt(2*j+1);z+=2n*Q*a**k/(k*b**k);}
 return z;
}
const ln2=lnNear(1n,3n);
const coef=Array.from({length:197},(_,x)=>{
 if(!x)return [];
 let y=1,m=0;while(2*y<=x){y*=2;m++;}
 const L=BigInt(m)*ln2+lnNear(BigInt(x-y),BigInt(x+y));
 return Array.from({length:K},(_,j)=>{
  const k=j+1;
  return (k%2?-1n:1n)*BigInt(x)*L**BigInt(k)/(Q**BigInt(j)*3n**BigInt(j)*f[k]);
 });
});
const strict=v=>v>eps?1:v< -eps?-1:0;
const bc=Array.from({length:K},(_,j)=>Array.from({length:j+1},(_,k)=>[bin(j,k),bin(D,k)]));
function eitherOr(b,sg,depth) {
 if(b.every(x=>strict(x)===sg))return "uniform";
 if(strict(b[0])===-sg||strict(b.at(-1))===-sg)return "opposite";
 if(!depth)return "unknown";
 let L=[b[0]],R=[b.at(-1)];
 while(b.length>1){b=b.slice(1).map((x,i)=>(x+b[i])/2n);L.push(b[0]);R.push(b.at(-1));}
 const l=eitherOr(L,sg,depth-1);if(l==="opposite")return l;
 const r=eitherOr(R.reverse(),sg,depth-1);if(r==="opposite")return r;
 return l==="uniform"&&r==="uniform"?"uniform":"unknown";
}
const cache=new Map();
function check(a,v){
 const x=a.join(),y=v.join(),c=x<y?x+"|"+y:y+"|"+x;if(cache.has(c))return cache.get(c);
 const p=Array.from({length:K},(_,j)=>a.reduce((z,x)=>z+coef[x][j],0n)-v.reduce((z,x)=>z+coef[x][j],0n));
 const b=bc.map(row=>row.reduce((s,[A,B],k)=>s+p[k]*A/B,0n));
 const l=strict(b[0]),r=strict(b[D]);let s=3;
 if(l*r===-1)s=1;
 else if(l&&r){const t=eitherOr(b,l,20);s=t==="uniform"?0:t==="opposite"?2:3;}
 cache.set(c,s);return s;
}
const fresh=()=>({pairs:0,candidates:0,hits:[]});
const area=fresh();
for(let S=4;S<=32;S++)pairs([...sortedComps(S,4)].map(x=>make(x,undefined,undefined)),S,check,area);
console.log({area});
const shapes=[];
for(let c=4;c<=32;c++)for(let r=4;r<=c;r++){
 if(!(c<=13||(c===14&&r===14)||r+c<=25||r*c<=128))continue;
 const G=new Map(),col=fresh();
 for(const a of sortedComps(r,4))for(const b of compositions(c,4)){
  const x=a.map((v,i)=>v*b[i]).sort((x,y)=>x-y),S=norm(x),k=x.join();
  if(!G.has(S))G.set(S,new Map());if(!G.get(S).has(k))G.get(S).set(k,make(x,a,b));
 }
 for(const [S,L] of G)pairs([...L.values()],S,check,col);
 shapes.push([r,c,col]);if(col.hits.length)console.log({r,c,col});
}
const count=fresh();for(const [r,c,o] of shapes){count.pairs+=o.pairs;count.candidates+=o.candidates;for(const s of [0,1,2,3])count[s]=(count[s]??0)+(o[s]??0);}
const hits=shapes.flatMap(([r,c,col])=>col.hits.map(h=>[r,c,h[0],h[1],h[4]]));
const expected=[
 [12,13,45,[2,2,20,21],[1,4,15,25]],
 [14,14,60,[2,3,25,30],[1,6,18,35]],
 [10,15,45,[2,2,20,21],[1,4,15,25]],
 [4,32,32,[2,2,14,14],[1,5,8,18]]
];
if(JSON.stringify(hits)!==JSON.stringify(expected)||area.pairs!==158905||area.candidates!==64||
   area[0]!==56||area[1]!==7||area[2]!==1||area[3]||
   JSON.stringify(area.hits[0].slice(0,2))!=="[32,[2,2,14,14]]"||area.hits[0][4].join()!=="1,5,8,18"||
   count.pairs!==522885||count.candidates!==364||count[0]!==323||count[1]!==37||count[2]!==4||count[3])
 throw Error("unexpected census");
console.log({count,hits});

```
