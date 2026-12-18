# One reset, four named classes: a sharp Collatz square-mark price of 533

In the positive odd-to-odd Collatz map, a square mark means an edge whose two endpoints sum to a square. In a hypothetical cycle let k count odd steps, h count halvings, and m count square marks. The local square-mark relaxation used in [the sharp 7433 certificate](https://github.com/eliottcassidy2000/math/blob/70fb281898c0698628e9538c67a4c3d16ec707a5/research/collatz-refine-only-one-reset-sharp-7433.md) can be sharpened to

    25k + 38h >= 533m.

Only the reset from base state 2247 changes. This is a cycle-shape inequality and the price is sharp for this one-source relaxation, not for actual Collatz cycles.

## Reset census

The source is a square mark with leading exponent 4 and residue 982 mod 1265. For a gap with n ordinary moves and g odd moves, h=n−g is at least g+3. A wildcard gap has n≥24. Therefore 25g+38h<820 permits exactly (n,g)=(24,10),(24,9),(25,11),(24,8). Name every odd-exponent word in those four cases, requiring the final incoming exponent to be odd. Their word counts are respectively 8, 91, 1, 314. Retain the old source and target square checks plus the exact mod-7 transfer on these words. All other wildcard resets at this same source can safely be priced at 820. All other sources stay unchanged.

At 24 moves and nine odds, the three lowest-slack arcs all come from the word 411112131 (digits denote the consecutive halving exponents), meet the next mark at exponent 4 and residue 716 mod 1265, and have old slack 14. The mod-7 lifts are 2→4, 3→3, 4→2. The cheapest lifted arc at (25,11) has old slack 378; the cheapest at (24,8) has slack 61. The 24-move, 10-odd census independently reproduces the previous two arcs of slack 1. We keep the old allowance for deferred pairs.

## 144 and 1440: keep the mark that the coarser read forgets

The [144-point permutation-lattice example](https://github.com/eliottcassidy2000/math/blob/4ebc3fda818ebfdfdf8fbcc23b2f7eb3773a9878/research/artin_integral_all_prime_permutation_gluing_sharp_144_20261214.md) loses a jointly fixed-point mark by forgetting the marked basis. The [tournament branch code](https://github.com/eliottcassidy2000/math/blob/e80bae02d406cef5f7f00f7dad8a73a6bc38c769/05-knowledge/results/prime_quotient_collatz_branch_code_20261201/README.md) gives two cores that agree after one wrap but differ by 1440 after two, when the third slot first matters. Here the analogous missing *data*, not an identity between the models, is the named chronological exponent word of a wildcard reset.

There is also a literal two-stage modular check. Mod 144=16·9, impose the dyadic and ternary square equations paired by that same word. Mod 1440=32·9·5, add one dyadic bit and the marked mod-5 endpoint, when the target exponent is known. For high target exponents, leave the mod-5 check undecided: their packed phase remembers the exponent modulo 54 but not modulo 4. The (24,9) class has 3185 word/target-phase pairs; 465 pass the 144 screen, and 310 survive the 1440 screen with this high-phase relaxation. The complete 81, 4096 and marked odd-prime checks plus mod-7 transport leave 173 lifted arcs. These smaller moduli are staged diagnostics already implied by the stronger checks; the improvement comes from naming the word on the reset, not from multiplying moduli on an unmarked test.

## Integer proof and exact replay

Use the original [Euler graph builder](https://github.com/eliottcassidy2000/math/blob/80636e93b264c30580ac500044fea1e78d0cec06/research/collatz-square-mark-mod7-breaks-the-530-face.md) through its line constructing G and d. Let s be its old reduced slack, so the slacks of a closed path sum to 25k+38h−530m. Use the mod-7 selective triangle lift there, with arbitrary transport on all other original cheap edges. Keep cheap edges and wildcard entries/exits through old slack 65, plus every added named arc at state 2247. With q=13, p=39, the rank test below stabilizes after 14 changing passes with maximum 741 on 71,031 vertices and 276,079 retained edges. For omitted edges 13·66>741+2·39, so the inequality is automatic. Summing around a cycle gives 13(25k+38h−530m)≥39m.

The old 13-mark witness still closes via the generic reset. Its lifted path, including the generic auxiliary, is:

    8610 11620 16422 63 35 33460 10234 15729 71029 11042
    10098 13244 17402 3773 8610

It pays exactly 39 old slack, so the coefficient 533 cannot improve without changing this graph. The next two reset costs are 820 at (25,10) and 821 at (24,7): naming both introduces separately cheap arcs (slacks 39 and 40), so raising the wildcard allowance alone does not certify the next expected coefficient.

Append this replay immediately after Euler's construction of G and d (do not include his subsequent test).

```js
const M=1265,src=2247,R0=982,S=[5,11,23,7].map(p=>new Set(Array.from({length:p},(_,x)=>x*x%p)));
function cap(i){const a=i<10120?2+2*Math.floor(i/1265):18+2*(i-10120);let ans=Infinity;for(let g=4;g<=12;g++)ans=Math.min(ans,25*g+38*Math.max(24-g,a+g-1));return ans-530;}
const inv=(v,m)=>{for(let j=1;j<m;j++)if(j*v%m===1)return j;throw Error("inverse")};
const image=(r,w,m)=>{for(const e of w)r=(3*r+1)*inv(pw(e,m),m)%m;return r};
const ps=[5,11,23,7];
const hit=(e,x,j)=>{const p=ps[j],b=pw(e,p);return S[j].has(((b+3)*(x%p)+1)*inv(b,p)%p)};
const A=71029,B=71030, pairs=new Set(["1442,1892","1892,1577","1577,1442"]);
function build(threshold,cut=95){
const E=[];function add(i,j,m,s){if(s<0)throw Error("old s negative"); E.push([i,j,m,s]);}
for(const [i,j,n,g,w] of G.E){const s=d[i]+25*g+38*(n-g)-530-d[j];if(s>cut)continue;
 if(s===0&&pairs.has([i,j].join())){for(let x=0;x<7;x++){const y=image(x,w,7);if(hit(4,x,3)&&hit(4,y,3)) add(7*i+x,7*j+y,1,s);}}
 else for(let x=0;x<7;x++)for(let y=0;y<7;y++)add(7*i+x,7*j+y,1,s);
}
for(let i=0;i<G.N;i++)for(let x=0;x<7;x++){
 for(const [j,m,s] of [[A,1,d[i]+cap(i)+(i===src?threshold-782:0)],[B,2,i<1265?d[i]+318:Infinity]])if(s<=cut)add(7*i+x,j,m,s);
 if(-d[i]<=cut){add(A,7*i+x,0,-d[i]);add(B,7*i+x,0,-d[i]);}
}
const rows=[];
for(let n=24;n<=Math.floor(threshold/31);n++)for(let g=4;g<=(n-3)/2;g++){if(25*g+38*(n-g)>=threshold)continue;
const stats=[0,0,0,0,0,0,0], hist={}; let details=[];
for(const w of comp(n-g-4,g-1))if(w.at(-1)&1){
  ++stats[0];const word=[4,...w],y=image(R0,word,M);
  for(let c=2;c<=70;c+=2){
    ++stats[1];if(!local(4,w,c,9,3)||!local(4,w,c,16,2))continue;
    ++stats[2];if(!local(4,w,c,32,2)||(c<18&&!hit(c,y,0)))continue;
    ++stats[3];if(!local(4,w,c,81,3)||!local(4,w,c,4096,2))continue;
    ++stats[4]; if(c<18&&![1,2].every(j=>hit(c,y,j)))continue;
    ++stats[5];const k=c<18?(c/2-1)*M+y:8*M+(c-18)/2;
    const s=d[src]+25*g+38*(n-g)-530-d[k];
    for(let x=0;x<7;x++){const z=image(x,word,7);if(hit(4,x,3)&&hit(c,z,3)){
     ++stats[6]; add(7*src+x,7*k+z,1,s); hist[s]=(hist[s]??0)+1;if(s<=30)details.push([word.join(""),c,y,x,z,s,7*k+z]);}}
  }
}
 rows.push({n,g,stats,hist,details});
}
return {E,rows};
}
function test(E,q,p){
const N=71031,R=new Int32Array(N); let passes=0, critical=0;
for(;passes<100;passes++){let ch=false;for(const [i,j,m,s] of E){const z=R[i]+p*m-q*s;if(z>R[j]){R[j]=z;ch=true}}if(!ch)break;}
for(const [i,j,m,s] of E)if(R[j]-R[i]===p*m-q*s)critical++;
return {passes,max:R.reduce((a,b)=>Math.max(a,b),0),critical};
}

const Z=build(820,65), report=test(Z.E,13,39);
if(Z.E.length!==276079 || report.passes!==14 || report.max!==741)
 throw Error(JSON.stringify(report));
const walk=[8610,11620,16422,63,35,33460,10234,15729,71029,
            11042,10098,13244,17402,3773,8610];
let s=0,m=0;
for(let k=1;k<walk.length;k++){
 const es=Z.E.filter(e=>e[0]===walk[k-1]&&e[1]===walk[k]).sort((a,b)=>a[3]-b[3]);
 if(!es.length)throw Error("witness edge");
 m+=es[0][2];s+=es[0][3];
}
if(s!==39 || m!==13)throw Error(JSON.stringify({s,m}));
console.log(report, Z.rows, {s,m});
```
