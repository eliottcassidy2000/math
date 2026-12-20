# The Paley quartic mod-32 predictor has two projective parity tests

The [corrected affine predictor](https://github.com/eliottcassidy2000/abstract-structures/blob/d022f77d0a2f0ae0c900e2be333c7b109b58a859/abstract-concepts/paley-quartic-mod32-affine-face-predictor.md) has 32 arc rows and four intercept rows. This note proves a reduction of that conjecture, not the two parity statements it leaves. Work over any finite field of odd size q≡3 mod 4.

**Exact reduction.** Order the four anchors together with infinity, and allow any reordering of these five projective points, sending the first, second and fifth to 0,1,∞. There are just two orbits on the normalized sign masks: sizes 12 and 20, represented by masks 0 and 1. The affine predictor's error in one chart vanishes mod 32 if and only if it vanishes in any transported chart. In the two representative charts the remaining assertions are:
- Mask 0: the number of x with character pattern **(−,+,+,−)** relative to (0,1,a,b) is **even**.
- Mask 1: the number with pattern **(+,+,+,−)** has parity **(q+1)/4 mod 2**.

Here mask bits, from least significant, are the positive signs of a−1,a,b,b−1,b−a. Character patterns read χ(x−a_i) with nonzero signs. This turns the universal 32-row statement into two scalar parity tests. It neither proves those parities nor concerns rational rank.

## Transport of the marks

Use homogeneous lifts v_i of the five anchors; for finite anchors use (a_i,1), and v_4=(1,0). Put s_ij=χ(det(v_j,v_i)), which equals χ(a_j−a_i) for finite anchors. Write T_i for the trace of the homogeneous double cover branched at all anchors except i with equation given by the product of their four determinants det(x,v_j). In the normalized ordered chart T=(-c_0,-c_1,-c_2,-c_3,z) in the notation of the corrected predictor: the infinity factor is −1 in the affine chart, and χ(−1)=−1. The predictor reads a_e·T=q+1+4D(q,e) mod32, where a_e consists of the four 1-or-3 coefficients and a final 1.

For a permutation p of the anchors, normalize its chart by a projective matrix A, writing A v_{p(j)}=λ_j w_j and scaling so χ(λ_4)=1. Then δ=χ(det A)=s_{p(0),p(4)} s_{p(1),p(4)} s_{p(0),p(1)}, and ε_j=χ(λ_j)=δ s_{p(j),p(4)} for j<4. Consequently:
```
s'_{jk} = δ ε_j ε_k s_{p(j),p(k)}
T'_j   = T_{p(j)} ∏_(k≠j) ε_k .
```
The trace formula follows by a change of projective variable in the full character sum: the common determinant occurs to the fourth power. This supplies a genuine S5 action on sign charts and sends all five elliptic factors with their twist signs retained.

Each T_i is divisible by 4 (full rational two-torsion, q≡3 mod4). Moreover T_i/4 mod2 is fixed by the signs: normalize so one retained point is infinity; a monic split cubic has a rational order-four point iff one root has both differences to the other roots square. This is the usual divisibility-by-two criterion applied to (r,0). A minus twist does not change T_i/4 mod2. Thus T_i/4≡(q+1)/4−1 when no such root exists, and ≡(q+1)/4 otherwise.

Now work mod8 on T/4. For each transported chart re-express its coefficient row in the old coordinates and call it r. Let u=r_4, an odd unit. The finite exact check below shows r−u a_e is divisible by 4 coefficientwise, and its dot product with T/4, evaluated using the above known parities, is precisely the transported intercept minus u times the old one. Thus the residuals differ by multiplication by the unit u. The check contains 32 masks × 120 reorderings × 4 field residues, all abstract sign states, so no point-count census is needed for this reduction. The stabilizers are D5 (order 10) and S3 (order 6).

## The two genus-five covers

For mask 0, replace the two 3 coefficients by −1; their known T_i/4 parities agree, so this changes nothing mod32. The signed row (+,−,−,+,+) has target q+1. For mask 1, replace its first three 3 coefficients by −1 and negate the equation; the known parities of those three entries equal (q+1)/4 mod2, so the signed row (+,+,+,−,−) has target −3(q+1).

These signed rows are the five elliptic traces of the twists of the degree-16 cover defined by y_i²=k_i(x−a_i), with χ(k) respectively (−,+,+,−) and (+,+,+,−). The trace decomposition can be seen by expanding the four factors 1+χ(k_i(x−a_i)): singleton and pair terms have genus zero, the four cubic subproducts and quartic supply the five genus-one traces. Equivalently this is the [genus-five generalized Humbert quotient structure](https://academic.oup.com/qjmath/article/76/1/95/7931587). The smooth cover has no rational points above any branch point in these two charts: at each finite branch one of the other three character tests fails, and infinity would require all four k_i to have the same squareclass. Therefore its point count is exactly 16 times the number of matching x. The required trace rows correspond to point count ≡0 and ≡4(q+1) mod32, respectively, giving the two parity tests above.

The distinction between one unramified fiber and the parity of their total number is the remaining issue. Divisibility by 16 is immediate from the 16 points per matching x; it does not supply the extra bit.

## Standalone finite check of the reduction

```js
const M="673523ac96c469e6a52a3c6eba3598ca", O={3:"06002000000200600020000660000200",7:"04000400444044400404040444440000",11:"02006000000600200060000220000600",15:"00004400444444000444040004440400"};
const ms=(x,m=8)=>(x%m+m)%m;
const perms=a=>a.length?a.flatMap((x,i)=>perms(a.filter((_,j)=>i!==j)).map(t=>[x,...t])):[[]];
const PS=perms([0,1,2,3,4]),E=[[1,2],[0,2],[0,3],[1,3],[2,3]];
function signs(e){let s=Array.from({length:5},()=>Array(5).fill(0));const put=(i,j,v)=>{s[i][j]=v;s[j][i]=-v;};put(0,1,1);for(let i=0;i<4;i++)put(i,4,1);E.forEach(([i,j],k)=>put(i,j,e&(1<<k)?1:-1));return s;}
function go(s,p){const d=s[p[0]][p[4]]*s[p[1]][p[4]]*s[p[0]][p[1]];
 const eps=p.map((i,k)=>k===4?1:d*s[i][p[4]]);
 const z=Array.from({length:5},(_,i)=>Array.from({length:5},(_,j)=>d*eps[i]*eps[j]*s[p[i]][p[j]]));
 return {e:E.reduce((a,[i,j],k)=>a+(z[i][j]>0?1<<k:0),0),z,t:eps.map((_,i)=>eps.reduce((a,x,j)=>j===i?a:a*x,1))};}
function row(e){return [...Array.from({length:4},(_,j)=>1+2*((parseInt(M[e],16)>>j)&1)),1];}
function transfer(e,p){const g=go(signs(e),p), nu=row(g.e), r=Array(5);p.forEach((x,i)=>r[x]=nu[i]*g.t[i]);return [g.e,r];}
function par(e,q){const s=signs(e);return [0,1,2,3,4].map(i=>{const p=[0,1,2,3,4].filter(j=>j!==i);p.push(i); // Make the omitted anchor infinity temporarily? cubic uses one retained anchor as infinity
 // Instead choose p=[i, retained0,retained1,retained2,retained3]; its face0 is a cubic.
 const v=p.slice(0,4), vv=[i,...v], g=go(s,vv);
 const v3=[1,2,3]; // 2-torsion divisible iff roots x_i−x_j both squares (other 2 roots)
 const four=v3.some(j=>v3.every(k=>k===j||g.z[k][j]===1));
 return ms((q+1)/4-+(!four),2);
 });}
const orbits=[];const covered=new Set;let fail=0,pass=0,baseFail=0;const violations=[];
for(let e=0;e<32;e++){const s=signs(e);if(!covered.has(e)){const o=[...new Set(PS.map(p=>go(s,p).e))].sort((a,b)=>a-b);o.forEach(x=>covered.add(x));orbits.push(o);}
for(const p of PS){
 const [ee,r]=transfer(e,p),base=row(e);
 const k=ms(r[4]);const diff=r.map((x,j)=>ms(x-k*base[j]));
 if(diff.some(x=>x%4)){baseFail++; if(violations.length<3)violations.push([e,p,ee,r,base,k,diff]);continue;}
 for(const q of [3,7,11,15]){
 const target=ms((q+1)/4+ +O[q][ee]),orig=ms((q+1)/4+ +O[q][e]);
 let diffVal=ms(diff.reduce((a,x,i)=>a+x*par(e,q)[i],0));
 if(ms(target-k*orig)===diffVal)pass++;else fail++;
 }
}}
if(baseFail||fail||pass!==15360||orbits.map(v=>v.length).join()!=="12,20")throw Error("projective reduction");
console.log({orbits,pass});
```
