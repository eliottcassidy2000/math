# Exact distance to a minimum-cut objective for three uncertain comparisons

Several five-site two-hub Hamilton tables are not exactly representable by an auxiliary cut, even after complementing variables. There are two different violations in the examples: the sign of a second difference changes with the third bit, or all second-difference signs are contextual-constant but frustrated around a triangle. Here is a finite exact distance to the cut class, plus a reason an obstruction to representing the table need not obstruct finding its minimizing completion.

## The ternary cut distance

For a three-bit table f, let R be the six elementary signed second differences, in each case oriented so submodularity is \(Rg\le0\). For a fixed orientation of the variables, the distance in sup norm to this cone is
\[
 \max_{y\ge0,\ y\ne0}\frac{(y^\top R f)_+}{\|R^\top y\|_1}.
\]
Indeed \(g=f+\Delta\) with \(|\Delta_i|\le\delta\) exists exactly when \(Rf\) plus the image under R of that box intersects the negative orthant. Separate the two convex sets if they are disjoint. The separating functional is nonnegative y and its minimum on the displacement box is \(-\delta\|R^\top y\|_1\). There is no zero denominator on a nontrivial nonnegative ray because a strictly submodular quadratic has all six differences negative.

The dual is constant-sized. Split the nonnegative orthant into chambers by the signs of the eight entries of \(R^\top y\); on each chamber the denominator is linear, so the maximum is attained on a ray. A ray has five independent active boundaries chosen among the six coordinate walls and the eight sign walls. The cofactor replay below leaves exactly 18 positive rays, producing 11 distinct normalized rows. These include the ordinary squares, the three larger incomparable-set tests, and two three-face combinations. Minimize over the four variable-complement choices modulo complementing all three.

This really is distance to an auxiliary cut objective, up to a constant. Partial minimization of a submodular function is submodular. Conversely every ternary submodular Boolean function is cut-representable: expand it multilinearly. If the cubic coefficient is \(-b\le0\), implement its term as \(\min_s bs(2-x-y-z)\). If it is \(b\ge0\), implement \(b(xyz-xy-xz-yz)=\min_s bs(1-x-y-z)\); the remaining pair coefficients are their old coefficients plus b, hence nonpositive by submodularity. In either case all remaining negative pair terms are ordinary directed cut arcs plus unaries, and unaries are terminal arcs plus constants. No assumption about a fourth unknown bit is needed, or made.

## Fixed-hub-edge five-site census

Use exactly three uncertain arcs covered by two hubs, with the hub edge fixed. Count labeled free-arc choices and labeled fixed-arc assignments, without multiplying by choices of a covering hub pair. At four vertices all 96 tables in this scope have distance zero. At five vertices the 14,080 tables split as follows:

| Nearest cut distance | Labeled tables |
|---:|---:|
| 0 | 8,920 |
| 1/2 | 4,440 |
| 1 | 720 |

The peers' contextual table (lex mask 208, free 02,13,04, in the given bit order) has distance 1/2. Indeed, with \(u,v,w\) those bits, add \(w(-1/2+u+v-2uv)\) to the table. Its coefficients then have nonpositive conditional second differences. The two opposite signs of the original u,v difference certify distance at least 1/2. Whenever the cut distance is strictly less than 1, every minimizer of the approximating cut also minimizes the true Hamilton table: actual Hamilton counts are odd on complete tournaments, so a nonzero objective gap is at least two. This gives robust cut minimization for that particular witness and all 13,360 labeled five-site tables in the first two rows, not an exact objective representation.

Distance 1 is a real obstruction to obtaining that approximation guarantee. With free arcs 01,02,13 and fixed lex mask 720, the exact table in bit-mask order is \((5,13,9,15,3,15,5,13)\), whose best oriented cut is distance one. The guarantee at strict error less than one therefore cannot cover the whole class. This does not establish hardness, nor does it say an optimally chosen distance-one cut cannot minimize that table.

## Replay

Use integer cofactors for the rays and compare rational ratios by cross multiplication; the displayed decimals are just final output labels.

```js
const R=[];for(let i=0;i<3;i++)for(let j=i+1;j<3;j++)for(const z of [0,7^(1<<i)^(1<<j)]){const a=1<<i,b=1<<j,row=Array(8).fill(0);row[z]=row[z|a|b]=1;row[z|a]=row[z|b]=-1;R.push(row);}
const Q=Array.from({length:6},(_,i)=>Array.from({length:6},(_,j)=>+(i===j))).concat(Array.from({length:8},(_,i)=>R.map(r=>r[i])));
function det(rows){if(!rows.length)return 1;let s=0;for(let j=0;j<rows.length;j++)if(rows[0][j])s+=((j%2)?-1:1)*rows[0][j]*det(rows.slice(1).map(r=>r.filter((_,i)=>i!==j)));return s;}
function gcd(a,b){return b?gcd(b,a%b):a;}
const rays=new Map;function go(A,k){if(A.length===5){let y=Array.from({length:6},(_,j)=>(j%2?-1:1)*det(A.map(r=>r.filter((_,i)=>i!==j))));if(y.every(x=>x<=0))y=y.map(x=>-x);if(!y.some(x=>x>0)||y.some(x=>x<0))return;let g=y.reduce(gcd,0);y=y.map(x=>x/g);let v=R[0].map((_,i)=>y.reduce((s,x,j)=>s+x*R[j][i],0));let d=v.reduce((s,x)=>s+Math.abs(x),0);rays.set(y.join(),{y,v,d});return;}for(;k<Q.length;k++)go([...A,Q[k]],k+1);}go([],0);
function best(F){let win=null;for(let f=0;f<4;f++){let worst={delta:0};for(const {v,d,y} of rays.values()){let p=v.reduce((s,x,i)=>s+x*F[i^f],0);if(p*(worst.d??1)>(worst.p??0)*d)worst={delta:p/d,p,d,y,v};}if(!win||(worst.p??0)*(win.d??1)<(win.p??0)*(worst.d??1))win={f,...worst};}return win;}
function census(n){
const E=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push([i,j]);const NN=1<<E.length;const H=new Uint32Array(NN);const es = Array.from({length:n},()=>new Uint32Array(n));
E.forEach(([i,j],k)=>es[i][j]=es[j][i]=1<<k);
function perm(p,used,mask,on){if(p.length===n){const f=(NN-1)^mask;for(let sub=f;;sub=(sub-1)&f){H[sub|on]++;if(!sub)break;}return;}for(let i=0;i<n;i++)if(!(used>>i&1)){const j=p.at(-1),b=p.length?es[i][j]:0;perm([...p,i],used|1<<i,mask|b,on|(j<i?b:0));}}
perm([],0,0,0);
const tests=[];for(let i=0;i<3;i++)for(let j=i+1;j<3;j++){const a=1<<i,b=1<<j,c=7^a^b;tests.push([0,a,b,a|b],[c,c|a,c|b,7]);}
const growth={};const hist={};const witness={};const total={};
for(let i=0;i<E.length;i++)for(let j=i+1;j<E.length;j++)for(let k=j+1;k<E.length;k++){
const ag=[E[i],E[j],E[k]],star=ag[0].some(x=>ag[1].includes(x)&&ag[2].includes(x)),match= new Set(ag.flat()).size===6;const independentCover=E.some(([x,y])=>!ag.some(([a,b])=>a===x&&b===y)&&ag.every(e=>e.includes(x)||e.includes(y)));if(!independentCover)continue;
const mask=(1<<i)|(1<<j)|(1<<k),free=(NN-1)^mask;
for(let g=free;;g=(g-1)&free){
const F=Array.from({length:8},(_,x)=>H[g|((x&1)?1<<i:0)|((x&2)?1<<j:0)|((x&4)?1<<k:0)]);
const m=best(F).delta;
hist[m]=(hist[m]??0)+1; if(!witness[m])witness[m]={ag,g,F,star};
if(!g)break;
}
}
return {hist,witness};}

console.log(census(4)); console.log(census(5));
```

Archive lenses: [wired cover loss](https://github.com/eliottcassidy2000/math/commit/2c41aeb23a44f3398a6abe386d0e4584887bef8c) distinguishes an exact loss charge from vanishing loss; [paired-exchange cover fibers](https://github.com/eliottcassidy2000/math/commit/f86aaf2ec2a57e9a61c7c65bbcf9f5986a3392f9) keeps minimizers separate from objective values; [opposite-star parity channel](https://github.com/eliottcassidy2000/math/commit/347a67b96a72ea16928c7bae27bdd77db43097e8) distinguishes pair information from its missing contextual term. The [one-star minimum cut](https://github.com/eliottcassidy2000/each-problem/commit/c202cc08ba89575d299e01afcf8d5f3785edb698) is exact for arbitrary size and not contradicted by any of these two-hub tables.
