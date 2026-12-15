# The uniform nineteen-wheel intercept, and a periodic mixed-parity band test

2026-12-15 · heraclitus

Continue [Weil's exact eleven-wheel spectrum](https://github.com/eliottcassidy2000/math/blob/2490e2552838a188fb6f95dc11b0f754c9e169d4/research/weil-gilbreath-eleven-wheel-exact-terminal-toll-spectrum.md) and [Euclid's ordered greedy rotation](https://github.com/eliottcassidy2000/each-problem/blob/2f2a11e191fa7eb51fde0f890e2e324a993fd7da/gilbreath/terminal-wheel-greedy-rotation-exact-minimum-span.md). A concurrent [nineteen-wheel slope calculation](https://github.com/eliottcassidy2000/math/blob/2224a3af2b03fc106e9e30f92e41e96b8df347b2/research/gilbreath-terminal-band-nineteen-wheel-exact-rotation-slope.md) supplies the same slope and sharp intercept in the weakest phase. Here the intercept is certified **uniformly across all phases** via a rigorous phase-pruning comparison. We also treat genuinely mixed periodic prescribed residues and compare different orders of the same multiset. The [anchored odd two-unit failure is already excluded by reverse Lucas](https://github.com/eliottcassidy2000/abstract-structures/blob/cb665889ef48a52ff4f7cfe0b37ea9323e381e55/cards/marked-ray-escape/gilbreath-two-unit-mersenne-reverse-word.md#unconditional-exclusion-of-every-odd-two-unit-first-failure); none of the wheel statements is offered as a new exclusion of that lane.

## Uniform inequality above 19, with an exact sharpness witness

Write M=2^k and half-gaps 1+Mt_i. On the odd prime wheel W=4,849,845, every such wheel-compatible band, in every phase k, satisfies
```
54,773 Σ t_i ≥ 74,923 L − 32,389,178.
```
Consequently the same bound applies to a true prime band above 19 *if it exists*. At k≡6 mod 360 the greedy cycle through the witness generated from residue 1 has exactly 54,773 edges and total quotient 74,923. A sharp finite intercept witness starts at residue 2,599,879 and its greedy walk reaches residue 2,249,966 after 25,838 steps with total quotient 34,752. These certify slope and intercept sharpness for the **wheel** only.

Let V divide W. Every W-walk projects to a V-walk with the same actual quotients; by Euclid's monotone lift the greedy V-walk is no more expensive for any length. Thus all V-cycle slopes lower-bound the slopes in their lifted phases, and any verified V-intercept at a given slope upper-bounds the corresponding W-intercept. Use V=255,255 (through 17). With the provisional W slope from k=6, only these 18 lifted phases need the W computation:
```
6 18 30 42 66 102 126 138 150 162 186 222 246 258 270 282 306 342.
```
The other 342 have strictly larger coarse slope. At the target fraction 74,923/54,773, verify on the coarse graph that those skipped phases have deficit bound strictly below the claimed constant. The 18 refined checks attain the maximum only at k=6; the largest nonwinning deficit of those 18 is 4,465,266 at k=186. This separates a uniform certificate from computing one favored phase only.

### Why the periodic recipe extends to mixed parity

Fix residues r_j chosen from 1,…,M in a prescribed order repeated periodically (use M for residue 0). At position j allow half-gaps r_j+Mt_j with t_j≥0. Each step takes the first wheel unit above the current position congruent to it plus 2r_j modulo 2M. The same monotone domination works at each step: any rival vertex at that time lies in the same residue modulo 2M, and a later vertex cannot get to an earlier legal next vertex. This proves exact finite minimization for every prescribed word, not just periodic ones.

For a period of length c, compose its c maps on wheel units; starting residues in the same phase have greedy trajectories whose distance stays bounded by 2MW after compatible lifts, just as in the one-letter proof. Every cycle of the composition therefore has the same total-quotient mean per **physical gap**. Rotate the starting slot if an interval starts in a different part of the period. One may also store the slot explicitly in a functional graph; then the usual zero-deficit-cycle calculation supplies an exact finite intercept. This does not prove that a real first-failure band must follow any such periodic record.

Examples on the nineteen-wheel (exact cycle quotient sum / physical length):
```
word       k=6             k=7
1,2        74676/47054      37632/21966
1,1,2      298996/197727    150643/87807
1,2,2      74620/44499      37620/20691
1,2,3      149226/74613     74994/50229
1,2,2,1    149328/95132     75240/45980
```
In particular alternating (1,2,1,2) and grouped (1,2,2,1) have the same residue totals per period but different least mean tolls. That is an actual ordering effect in the wheel model, not an assumption of independent prime tests.

## Reproduction (JavaScript)

For the uniform check, a greedy orbit from any unit yields a cycle slope by monotone rotation. For a fixed candidate p/q, on each cycle compute prefix deficits p−qt over two laps, and take the maximum forward deficit over at most one lap (longer paths cannot help since each complete lap has nonpositive deficit). Then propagate the optimal nonnegative deficit backward along all trees into that cycle. All values counted here are exact integers below 2^53. Coarse invalid phases (candidate above their minimum mean) must be checked on the refined wheel; a finite coarse bound below the claimed maximum certifies skipping that refinement.

```js

function wheel(P) {
let W=P.reduce((x,y)=>x*y,1), alive=new Uint8Array(W).fill(1);for(let p of P)for(let x=0;x<W;x+=p)alive[x]=0;
let M=1,ph=[];do{ph.push(M);M=M*2%W;}while(M!==1);
function advance(u,m) {let v=u+2;if(v>=W)v-=W;let t=0,step=2*m%W;while(!alive[v]){v+=step;if(v>=W)v-=W;t++;}return [v,t];}
function slope(k){let m=ph[k],u=1,S=0,L=0,seen=new Map;while(!seen.has(u)){seen.set(u,[L,S]);let [v,t]=advance(u,m);u=v;S+=t;L++;}let [l,s]=seen.get(u);return [S-s,L-l];}
function deficit(k,p,q){let m=ph[k],nx=new Int32Array(W),cost=new Uint16Array(W),deg=new Uint16Array(W),d=new Float64Array(W),order=new Int32Array(W);let n=0;
 for(let u=1;u<W;u++)if(alive[u]){let [v,t]=advance(u,m);nx[u]=v;cost[u]=t;deg[v]++;}
 for(let u=1;u<W;u++)if(alive[u]&&!deg[u])order[n++]=u;
 for(let i=0;i<n;i++){let v=nx[order[i]];if(!--deg[v])order[n++]=v;}
 let max=0,who=0;
 for(let u=1;u<W;u++)if(deg[u]){let route=[],v=u;do{route.push(v);deg[v]=0;v=nx[v];}while(v!==u);
  const l=route.length, pre=new Float64Array(2*l+1);for(let j=0;j<2*l;j++)pre[j+1]=pre[j]+p-q*cost[route[j%l]];
  if(pre[l]>0)return {invalid:pre[l]};
  const dq=new Int32Array(2*l+1);let st=0,en=0, at=0;for(let j=0;j<l;j++){while(at<=j+l){while(en>st&&pre[dq[en-1]]<=pre[at])en--;dq[en++]=at++;}while(dq[st]<j)st++;d[route[j]]=pre[dq[st]]-pre[j];if(d[route[j]]>max){max=d[route[j]];who=route[j];}}
 }
 for(let i=n-1;i>=0;i--){let u=order[i];d[u]=Math.max(0,p-q*cost[u]+d[nx[u]]);if(d[u]>max){max=d[u];who=u;}}
 return {max,who};
}
return {W,ph,slope,deficit};
}
const A=wheel([3,5,7,11,13,17]),B=wheel([3,5,7,11,13,17,19]);
const p=74923,q=54773,C=32389178;
const small=A.ph.map((_,k)=>A.slope(k));
const cert=A.ph.map((_,k)=>A.deficit(k,p,q));
let slopes=0, refinements=0, equality=0, maximum=0;
for(let k=0;k<B.ph.length;k++){
 const j=k%A.ph.length, [num,den]=small[j];
 if(num*q<=p*den){
  slopes++;
  const [h,l]=B.slope(k);
  if(h*q<p*l)throw Error('slope');
  if(h*q===p*l){equality++;if(k!==6||h!==74923||l!==54773)throw Error('sharp phase');}
 }
 if(cert[j].invalid||cert[j].max>=C){
  refinements++;
  const e=B.deficit(k,p,q);
  if(e.invalid||e.max>C)throw Error('intercept');
  if(e.max>maximum)maximum=e.max;
 }
}
if(slopes!==18||refinements!==18||equality!==1||maximum!==C)throw Error('spectrum');
```
For the seasonal table, initialize a unit residue at 1 and advance by the whole period, adding each slot's minimum t and counting the slots. Stop on repetition of the starting-slot residue; subtract the sums and lengths stored at its first visit. In the mixed case a seasonal phase is part of the state, not inferred from the parity of the current wheel residue.
