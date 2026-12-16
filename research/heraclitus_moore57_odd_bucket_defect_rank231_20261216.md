# Addressed odd buckets raise the double-Gewirtz rational rank floor to 231

This strengthens the [rank-230 partial-duplication bound](https://github.com/eliottcassidy2000/math/commit/d2d4e620), using [Hardy’s full pair kernel](https://github.com/eliottcassidy2000/math/commit/f445d0e5) and [Cauchy’s eight-coset decomposition](https://github.com/eliottcassidy2000/math/commit/031d6545). The transferable idea from the [separate arithmetic comparison](https://github.com/eliottcassidy2000/absolute-shtuka/commit/11748c50) is to retain addressed residue marks, not merely a count. No arithmetic assertion is used to prove the graph result.

**Both Gewirtz marks are required.** For a doubled residual strip, let j be the number missing from its maximum of 28 opposite duplicated pairs. Thus there are 2j singleton slots. Let w be its multiplicity vector on the 144-element pointwise stabilizer. The spectral deficit is

    Delta = 90 ||w||² + 396·56²/144 − wᵀDw.

The pointwise lower bounds used for j=0,1,2,3,4,5 and beyond are respectively **240, 166, 113, 60, 8, 0**, with proof below.

## Odd agreement buckets and the two sign halves

For an absent star t, the weighted stabilizer elements sending t to one fixed image form an agreement bucket. Its cardinality is the intersection of the given strip with a distinct strip of that star. The [fixed-count census and disjointness tests](https://github.com/eliottcassidy2000/math/commit/f5733b82) force bucket sizes 0,1,2,4,6,8,14, with no 14 together with another size at least eight. **Every odd bucket has size one.** This holds separately at all 54 absent stars.

The cross kernel between the two sign halves is identically two, verified by the appended replay. At masses b₁+b₂=56, the exact split penalty is 3b₁b₂/2 plus each half’s own defect relative to 90||wᵢ||²+(198/72)bᵢ². These own defects are nonnegative by the quotient-plus-edge decomposition (valid at arbitrary total mass). A half supported on a single slot of weight b has defect (155/4)b², since D(g,g)=54. Thus if j=0, the split 2|54 costs at least 317 and larger even splits cost at least 312. If j=2, the split 1|55 costs at least 165/2+155/4>120, and other splits already exceed 120. For j=3,4 any split costs at least 165/2.

**Zero missing pairs.** In one half the quotient-plus-ternary bound leaves only four ordered coset mass patterns below 272, each with lower bound 144. Their entries are 4 and 10. The exact census checks every way to match all edges in these patterns; none survives the absent-star test. For these patterns every mass is congruent modulo three, hence any nonzero centered edge discrepancy costs at least 96 (the least nonzero centered even triple with integral mean has squared norm eight). So every admissible even vector has defect at least 240; all one-half coset profiles except these four have defect at least 272. The distinct-half case was already costs at least 312.

**One missing pair.** Replace the two singletons by a double on either of the two slots with equal probability. Where their addressed values agree the bucket does not change. Where they differ they occupy two size-one buckets by the odd bucket rule. Replacing \((1,1)\) by \((0,2)\) or \((2,0)\) preserves the two fixed-count conditions. The two even vectors are therefore admissible for this local test without assuming they are genuine completions. Their average quadratic form is the original plus \(108-2D_{g,h}\), and the even baseline rises by 180. If both slots are in the same coset, \(D_{g,h}=0\) and the defect is at least \(240-72=168\). If in different cosets on the same half, either both even vectors have defect at least 272, or one has one of the four exceptional profiles and the other differs by a transfer of two between distinct cosets. The replay checks that every such transfer gives quotient-plus-ternary bound at least 384, so the rounded average defect is still at least 272. If the two slots are on opposite halves, at least one rounded vector is split; in fact if one is unsplit the other has masses \(2|54\), so the rounded average is at least \((240+317)/2>272\). In both different-coset cases \(D_{g,h}\le12\) yields original defect at least \(272-96=176\). We use only 166 in the convex table.

**Two or three missing pairs.** In one sign half, let mᵢ be the mass and cᵢ the number of singleton slots in coset i. Use 0≤cᵢ≤min(mᵢ,18−mᵢ), cᵢ≡mᵢ mod 2, with totals 56 and 2j. On one matched edge, relax the parities of the triple masses to all parity weights possible by distributing cᵢ singletons into three bins of capacity three. XOR of two parity vectors of weights a,b can have weights |a−b|, |a−b|+2, …, min(a+b,6−a−b). For each such weight k, minimize 12Σdₗ²−4(mᵢ−mₕ)² over three integer differences summing to mᵢ−mₕ with exactly k odd entries. A minimizing triple for any assigned set of parities has range at most four: if the largest and smallest differ by more than four, transferring two strictly improves. The radius-five search in the replay thus suffices. This keeps exact edge parity weights but relaxes compatibility across edges. With the exact quotient penalty it certifies defects at least 120 and 63.

**Four missing pairs.** The [concurrent 81-chart census](https://github.com/eliottcassidy2000/math/commit/bab44d3e) and [affine-code description](https://github.com/eliottcassidy2000/math/commit/e42c4bec) establish the abstract zero states before the absent-star test. The same census leaves only mᵢ=7 and cᵢ=1 in every coset when the defect is below eight. Each edge must match the triple masses exactly, hence must match the one odd triple on each side. Across K(4,4) there are only 81 surviving assignments of the singleton slots. In every absent star a doubled slot must avoid the occupied odd buckets. In none of the 81 assignments are there three eligible doubled slots in each coset; the explicit check uses every absent star.

## Joint duplicate budget and rank

Let u≥v be the fractions of doubled residual strips, swapping axes if necessary, and n=56(55−m), where m counts removed persistent colors. Apply Jensen on the doubled rows using the convex, decreasing, piecewise-linear interpolation F of the displayed conservative bounds. The exact total missing-pair budget over all rows is 28(1−v)n, so the average defect charge is at least u F(28(1−v)/u), with zero charge at u=0. Subtract it from 23284−3348u+5040v. For fixed u the result increases with v: 28 times the largest absolute slope of F is at most 2072, less than 5040. At v=u, the breakpoints are u=28/(28+j), j=0,…,5, plus zero. At each listed breakpoint the value is 23284 + 28(1692−F(j))/(28+j). The maximum is **23284+28·1632/31 = 24758.064516…**, at j=3.

Center away the Gram eigenvalue 3136 and use Cauchy–Schwarz as before. This gives rank at least m+1+ceil((56n−3136)²/(Bn−3136²)), with B the preceding maximum. The integer replay gives **231** for m≤36 and **240** for m≤34. Rank 231–239 is therefore limited to the 36-persistent-color boundary, since m=35 was separately excluded. The unrestricted existence question and all-field rank are unchanged.

## Exact replay

Run the [pinned Cauchy replay](https://github.com/eliottcassidy2000/math/blob/031d6545898f8b871f18f5941fa9065c156fa64b/research/moore57-gewirtz-even-multiplicity-coset-defect-rank229.md#exact-block-and-arithmetic-certificate) and append the following JavaScript in the same scope. It reuses the verified stabilizer and the eight-coset table.

```js
const ci=cos.map(q=>q.map(g=>K.findIndex(h=>key(g)===key(h))));const otherSide=K.find((_,i)=>!S.has(i));
if(ci.flat().some(i=>i<0)||D.some((r,i)=>r.some((v,j)=>i!==j&&v>12n)))throw Error("max agreement");
if(ci.flat().some(i=>ci.flat().some(j=>agree(K[i],otherSide.map(x=>K[j][x]))!==2)))throw Error("cross-half block");
const cN=C.map(r=>r.map(Number));
function qform(m){return m.reduce((s,x,i)=>s+90*x*x-x*cN[i].reduce((a,y,j)=>a+y*m[j],0),198*56**2/8)/9}
const M=Array(8), mass=[];
function ev(i,sum,ss){
 if(sum>56||sum+18*(8-i)<56||2*ss>=272)return;
 if(i===8){let z=qform(M);for(let j=0;j<8;j++)for(const k of graph[j])if(k>j&&(M[k]-M[j])%3)z+=32;if(z<272){if(z!==144)throw Error("coset near profile");mass.push(M.slice());}return;}
 for(let a=0;a<=18;a+=2){M[i]=a;ev(i+1,sum+a,ss+(a-7)**2);}
}ev(0,0,0);if(mass.length!==4)throw Error("profile count");
for(const a of mass)for(let i=0;i<8;i++)for(let j=0;j<8;j++)if(i!==j){
 const m=a.slice();m[i]+=2;m[j]-=2;let b=qform(m);
 for(let k=0;k<8;k++)for(const h of graph[k])if(h>k&&(m[k]-m[h])%3)b+=32;
 if(b<384)throw Error("adjacent mass profile");
}

{
const match=ci.map((v,i)=>ci.map((z,j)=>graph[i].includes(j)?v.map(x=>z.map(y=>D[x][y]===12n)):null));const out=[];for(const mu of mass){let opts=ci.map((v,i)=>Array.from({length:512},(_,s)=>s).filter(s=>v.filter((_,t)=>s>>t&1).length===mu[i]/2).map(s=>({s,counts:ci.map((z,j)=>match[j][i]?.map(r=>r.reduce((n,b,k)=>n+(b&&(s>>k&1)?2:0),0)))}))); let states=0,leaves=0;function dfs(o,sol){states++;if(sol.filter(x=>x!==undefined).length===8){leaves++; for(let t=0;t<56;t++)if(t!==0&&t!==6){let counts=new Uint8Array(56);for(let i=0;i<8;i++)for(let j=0;j<9;j++)if(sol[i].s>>j&1)counts[K[ci[i][j]][t]]+=2;if(counts.some(x=>![0,2,4,6,8,14].includes(x))||counts.includes(14)&&counts.filter(x=>x>=8).length>1)return; } return sol;}let ord=Array.from({length:8},(_,i)=>i).filter(i=>!sol[i]).sort((i,j)=>o[i].length-o[j].length),i=ord[0];for(let a of o[i]){let q=o.slice(),ok=true;for(let j of graph[i])if(!sol[j]){q[j]=q[j].filter(b=>match[i][j].every((row,t)=>{let z=row.indexOf(true);return 3*(a.counts[j][z]-b.counts[i][t])===mu[i]-mu[j]}));if(!q[j].length){ok=false;break;}}if(ok){let s=sol.slice();s[i]=a;const u=dfs(q,s);if(u)return u;}}}out.push([mu,dfs(opts,Array(8).fill(undefined))?.map(x=>x.s),states,leaves]);}if(out.some(r=>r[1]!==undefined||r[3]!==7290))throw Error('even support certificate');
}
function relax(ODD,CUT,C){
const near=(s,k)=>{let best=Infinity;for(let x=Math.floor(s/3)-5;x<=s/3+5;x++)for(let y=Math.floor(s/3)-5;y<=s/3+5;y++){let z=s-x-y;if((x&1)+(y&1)+(z&1)===k)best=Math.min(best,12*(x*x+y*y+z*z)-4*s*s);}return best};
const T=Array.from({length:37},(_,s)=>Array.from({length:4},(_,k)=>near(s,k)));
const ED=graph.flatMap((xs,i)=>xs.filter(j=>i<j).map(j=>[i,j]));
const poss=[[0],[1],[0,2],[1,3],[0,2],[1,3],[0,2],[1,3],[2]];
const m=Array(8).fill(0),o=Array(8).fill(0),hit=[];let n=0,best=Infinity;
function alloc(k,left,base){if(k===8){if(left)return;let g=base;for(const [i,j] of ED){let a=Infinity;for(const u of poss[o[i]])for(const v of poss[o[j]])for(let h=Math.abs(u-v);h<=Math.min(u+v,6-u-v);h+=2)a=Math.min(a,T[Math.abs(m[i]-m[j])][h]);g+=a;}best=Math.min(best,g);if(g<CUT)hit.push([m.slice(),o.slice(),g]);return;}
for(let u=m[k]&1;u<=Math.min(left,m[k],18-m[k]);u+=2){o[k]=u;alloc(k+1,left-u,base);}}
function go(k,s,n2,par){if(2*n2>=CUT||par>ODD||s>56||s+18*(8-k)<56)return;if(k===8){if(s!==56)return;let q=m.reduce((a,x,i)=>a+90*x*x-x*C[i].reduce((b,c,j)=>b+c*m[j],0),198*56**2/8)/9;if(q<CUT){n++;alloc(0,ODD,q);}return;}for(let x=0;x<=18;x++){m[k]=x;go(k+1,s+x,n2+(x-7)**2,par+(x&1));}}go(0,0,0,0);if(ODD!==8&&hit.length)throw Error("parity bound");if(ODD===8&&(hit.length!==1||hit[0][0].some(x=>x!==7)||hit[0][1].some(x=>x!==1)))throw Error("odd profiles");
}
relax(4,120,cN);relax(6,63,cN);relax(8,8,cN);
{
const A=[0,3,6,7],B=[1,2,4,5], opts=[];let ct=0, survives=0, max=0;for(let z=0;z<9**4;z++){const a=A.map((_,i)=>Math.floor(z/9**i)%9),b=B.map(j=>Array.from({length:9},(_,p)=>p).filter(p=>A.every((i,k)=>D[ci[i][a[k]]][ci[j][p]]===12n)));if(!b.every(x=>x.length))continue;if(b.some(x=>x.length!==1))throw Error("uniqueness");ct++;const p=Array(8);A.forEach((i,k)=>p[i]=a[k]);B.forEach((i,k)=>p[i]=b[k][0]);const s=p.map((x,i)=>ci[i][x]);const odd=Array.from({length:56},(_,t)=>{let q=new Uint8Array(56);for(const g of s)q[K[g][t]]++;return q});if(odd.some((q,t)=>t!==0&&t!==6&&q.some(x=>x>1&&(x&1))))continue;const f=ci.map((v,i)=>v.filter((g,h)=>p[i]!==h&&odd.every((q,t)=>t===0||t===6||!(q[K[g][t]]&1))));max=Math.max(max,Math.min(...f.map(v=>v.length)));if(f.every(v=>v.length>=3)){survives++;opts.push([p,f.map(v=>v.length)]);}}if(ct!==81||survives)throw Error('odd support certificate');
}
const F=[240,166,113,60,8,0];for(let k=0;k<4;k++)if(F[k]-2*F[k+1]+F[k+2]<0)throw Error("convex");if(Math.max(...F.map((v,j)=>23284+(1692-v)*28/(28+j)))!==23284+(1692-60)*28/31)throw Error("trace");
function rr(m){const n=56n*BigInt(55-m),x=31n*(56n*n-3136n)**2n,y=(23284n*31n+(1692n-60n)*28n)*n-31n*3136n**2n;return m+1+Number((x+y-1n)/y);}
if(Math.min(...id.slice(0,37).map(rr))!==231||Math.min(...id.slice(0,35).map(rr))!==240)throw Error("rank");

```
