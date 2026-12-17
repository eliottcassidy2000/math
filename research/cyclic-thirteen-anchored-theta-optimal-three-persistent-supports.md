# The marked cyclic thirteen theta needs sixteen comparisons at mod 81

The [live two-branch result](https://github.com/eliottcassidy2000/math/blob/fa83be713b74acc6c6d877c78304c9ecce972448/research/cyclic-thirteen-marked-theta-two-branches-exact-mod81-refuel.md) priced lifting just the two *minimum* mod-27 tables. Spending five instead of four new positions at mod 27 could have allowed a 15-edge support to persist. The census exhausts this alternative. **The marked ten-edge theta mod-9 table takes exactly sixteen positions at mod 81. There are exactly three labelled sixteen-position continuations modulo 81. All three persist to every 3-adic precision and independently to every 13-adic precision on their same physical supports.** This is anchored to the named theta, does not rule out a cheaper unmarked start, and does not require the literal real arrow signs to survive.

### Exhaustion and replay

Use the signed circulant A and named kernel-wedge columns in the [second-digit source](https://github.com/eliottcassidy2000/math/blob/e2c2d762e3d6991f4c4e111c8e02ce7358a49982/research/cyclic-thirteen-sparse-second-digit-frieze-repair.md). Start C=A with theta path increments +6,−3,−3 along (0,9), (0,4,1,6,12,9), (0,10,2,11,9). An edit ij contributes a column with +1 at vertex i and −1 at j, followed by its 21-entry kernel wedge. At a step from d to 3d, d=9 or 27, use vertices 0 through 5 as invertible block P. For each free index f=6,…,12 take the vector with free coordinates e_f and leading coordinates solving C_PP v=−C_Pf modulo 3d. These vectors make the columns of V. The next target is (−C·1/d, −upper(Vᵀ C V)/d) mod 3; reduce numerators modulo 3d before dividing by d. Use the original mod-3 kernel wedges as the linear response to changes dE.

Reduce all columns and the target by the span of already-used edges. For r new nonzero digits, hash all signed floor(r/2)-subsets by reduced vector; enumerate signed ceil(r/2)-subsets and look up their target complements. Keep distinct physical edges, deduplicate, and solve for old digits. All reused column matrices in this census had independent columns, so old digits are unique. Keeping the row-score residual in the next target permits using the usual 0,1,2 representatives throughout. Take the union of supports across digits.

| New at mod 27 | Mod-27 solutions | Mod-81 completions with total ≤16 |
|---:|---:|---:|
| 4 | 2 | 1, adding 2 |
| 5 | 10 | 1, adding 1 |
| 6 | 149 | 1, adding 0 |

Fewer than four new at mod 27 is [already excluded on this theta](https://github.com/eliottcassidy2000/math/blob/39f33ddef8e06616cbc29c392baf7bed320b1dda/research/cyclic-thirteen-marked-theta-next-digit-refuel-obstruction.md). Neither four-edge continuation lifts to mod 81 with ≤1 further edge; none of the ten five-edge continuations lifts on its own support. This proves the minimum even if the intermediate objective is relaxed. Here are the new mod-27 edges and their nonzero coefficients for each successful route; the old digits are recovered by back-substitution:
- Four: (1,11):1 (2,5):1 (4,11):1 (5,10):1. Mod 81 adds (0,11):1 (1,9):2.
- Five: (2,8):2 (4,6):2 (4,12):2 (8,12):2 (10,12):2. Mod 81 adds (0,8):1.
- Six: (0,2):2 (1,3):2 (2,9):2 (3,6):2 (4,6):1 (4,10):2. No new mod-81 edge.

### Rational witnesses at 3 and matching supports at 13

These are upper-entry increments to A, negated on the transpose. Zero is shown as a dash. A4, A5, A6 designate the number of new mod-27 positions. Every final support has sixteen positions.
```
edge   A4       A5       A6
0,2    -        -        18
0,4    3/5      3/2      -3
0,8    -        -27/8    -
0,9    -6/5     -3/4     6
0,10   6        21/8     -21
0,11   -27/5    -        -
1,3    -        -        9/5
1,4    -12/5    -3/5     -12/5
1,6    3/2      3/5      3/5
1,9    -27/10   -        -
1,11   18/5     -        -
2,5    9        -        -
2,8    -        9/2      -
2,9    -        -        -9
2,10   -15      -3/2     30
2,11   6        -3       -3
3,6    -        -        9/5
4,6    -        9/5      18/5
4,10   -        -        -9
4,11   -9/5     -        -
4,12   -        -9/10    -
5,10   9        -        -
6,12   3/2      12/5     6
8,12   -        9/8      -
9,11   -12/5    3        3
9,12   -3/2     -15/4    -6
10,12  -        9/8      -
```
The replay checks exact row sums and rational rank. Multiply each full corrected table by 40. The leading six-by-six Pfaffians are 1,740,800, 70,400, and 1,280,000, all 3-adic units. All 21 Pfaffians on those six indices plus two remaining indices vanish in each case. This is equivalent to the remaining Schur block being zero, certifying rank six over Q and three planes at every power of 3. The tables reduce to the named marked theta mod 9 and give the three mod-81 branches.

**The same supports work at 13.** Starting from the original A, add +39 along 0→4→11→0 on A4's support; −39 along 1→4→6→1 on A5's; or +39 along 0→2→9→0 on A6's. Row scores stay zero and entries stay fixed mod 13. The Pfaffian on vertices 0–11 is originally 351; changing by t times the oriented triangle gives 351−9t, 351+9t, or 351−9t. Verify the slope at t=1; each triangle circulation is a rank-two wedge, so the Pfaffian depends affinely on t. The score relation gives the last row and column from the first twelve. Hence the vanishing cofactor gives rank at most ten, and the first digit already has rank ten. This supplies five planes at every power of 13.

For a joint finite precision, choose a spanning forest of the support, combine ternary rational and thirteen-adic triangle corrections on its non-tree edges by CRT, then derive tree coefficients by exact row balance. This gives one integer comparison table at each pair of precisions, not one rational table with two incompatible ranks.

## Executable replay (JavaScript)

The fixed leading block eliminates its internal frieze coordinates. The remaining 21 alternating coordinates and 13 score coordinates are simultaneous linear reads of each new digit. Old marked comparisons are quotiented out for the subset search and recovered by back-substitution. This retains the named marks when low-order counts alone cannot see which lifts will survive.

```js

const mod=(x,q=3)=>(x%q+q)%q;
const R=[...Array(13).keys()], E=R.flatMap(i=>R.slice(i+1).map(j=>[i,j]));
const A=R.map(i=>R.map(j=>i===j?0:[1,3,7,8,9,11].includes(mod(j-i,13))?1:-1));
const pairs=R.slice(6).flatMap(i=>R.slice(i+1).map(j=>[i-6,j-6]));
function inv(a,q){for(let x=1;x<q;x++)if(mod(a*x,q)===1)return x;throw Error("nonunit");}
function nullFrame(C,q){
 const X=C.slice(0,6).map(r=>r.map((x,j)=>mod(j<6?x:-x,q)));
 for(let i=0;i<6;i++){let j=X.findIndex((r,k)=>k>=i&&r[i]%3);if(j<0)throw Error("pivot");[X[i],X[j]]=[X[j],X[i]];let u=inv(X[i][i],q);X[i]=X[i].map(x=>mod(x*u,q));for(let k=0;k<6;k++)if(k!==i){u=X[k][i];X[k]=X[k].map((x,l)=>mod(x-u*X[i][l],q));}}
 return R.map(i=>R.slice(6).map(j=>i<6?X[i][j]:Number(i===j)));
}
const V=nullFrame(A,3);
const col=E.map(([i,j])=>R.map(k=>mod(Number(k===i)-Number(k===j))).concat(pairs.map(([a,b])=>mod(V[i][a]*V[j][b]-V[j][a]*V[i][b]))));
const zero=()=>Array(34).fill(0), add=(x,y,k=1)=>x.map((v,i)=>mod(v+k*y[i]));
const key=x=>String.fromCharCode(...x); 
function lift(C,O,d,max){
 const N=nullFrame(C,3*d);
 const t=C.map(r=>-r.reduce((s,x)=>s+x,0)).concat(pairs.map(([a,b])=>-E.reduce((s,[i,j])=>s+C[i][j]*(N[i][a]*N[j][b]-N[j][a]*N[i][b]),0))).map(x=>{if(x%d)throw Error("bad previous lift");return mod(x/d);});
 const pivot=[];
 function reduce(v){let c=Array(O.length).fill(0);for(const [j,w,k] of pivot){const a=v[j];if(a){v=add(v,w,-a);c=add(c,k,a);}}return [v,c];}
 O.forEach((e,i)=>{const [v,c]=reduce(col[e]),j=v.findIndex(Boolean);if(j<0)throw Error("dependent old marks");const u=inv(v[j],3);const k=c.map((x,l)=>mod(u*(Number(l===i)-x)));pivot.push([j,v.map(x=>mod(x*u)),k]);});
 const free=E.map((_,i)=>i).filter(i=>!O.includes(i)), D=free.map(e=>reduce(col[e])[0]), tar=reduce(t)[0];
 function walk(r,fn,j=0,s=zero(),l=[]){if(!r){fn(s,l);return;}
  for(let i=j;i<=free.length-r;i++)for(let k=1;k<=2;k++)walk(r-1,fn,i+1,add(s,D[i],k),l.concat([[i,k]]));}
 const totals=[];
 for(let r=0;r<=max;r++){
 const map=new Map(), seen=new Set(), out=[];
 walk(r>>1,(s,l)=>{const k=key(s),a=map.get(k);if(a)a.push(l);else map.set(k,[l]);});
 walk(r-(r>>1),(s,l)=>{for(const h of map.get(key(add(tar,s,-1)))??[]){const g=h.concat(l).sort((a,b)=>a[0]-b[0]);if(g.some((x,i)=>i&&x[0]===g[i-1][0]))continue;const k=JSON.stringify(g);if(seen.has(k))continue;seen.add(k);const residual=g.reduce((v,[i,k])=>add(v,col[free[i]],-k),t);const [z,c]=reduce(residual);if(z.some(Boolean))throw Error("projection");const M=C.map(r=>r.slice());const digits=O.map((e,i)=>[e,c[i]]).concat(g.map(([i,k])=>[free[i],k]));for(const [e,k] of digits){let [i,j]=E[e];M[i][j]+=d*k;M[j][i]-=d*k;}out.push({M,O:O.concat(g.map(([i])=>free[i])),fresh:g.map(([i,k])=>[E[free[i]],k])});}});
 totals.push(out);
 }
 return totals;
}
const C=A.map(r=>r.slice()),O=[];
for(const [es,h] of [[[0,9],6],[[0,4,1,6,12,9],-3],[[0,10,2,11,9],-3]])for(let i=1;i<es.length;i++){const a=es[i-1],b=es[i];C[a][b]+=h;C[b][a]-=h;O.push(E.findIndex(([x,y])=>x===Math.min(a,b)&&y===Math.max(a,b)));}
const layers=lift(C,O,9,6);const result=layers.map((L,r)=>[L.length,L.flatMap(x=>lift(x.M,x.O,27,6-r).flatMap((F,s)=>F.map(y=>[s,x.fresh,y.fresh])))]);

if(JSON.stringify(result)!=="[[0,[]],[0,[]],[0,[]],[0,[]],[2,[[2,[[[1,11],1],[[2,5],1],[[4,11],1],[[5,10],1]],[[[0,11],1],[[1,9],2]]]]],[10,[[1,[[[2,8],2],[[4,6],2],[[4,12],2],[[8,12],2],[[10,12],2]],[[[0,8],1]]]]],[149,[[0,[[[0,2],2],[[1,3],2],[[2,9],2],[[3,6],2],[[4,6],1],[[4,10],2]],[]]]]]")throw Error("census");
const tab=[["0,2","-","-","18"],["0,4","3/5","3/2","-3"],["0,8","-","-27/8","-"],["0,9","-6/5","-3/4","6"],["0,10","6","21/8","-21"],["0,11","-27/5","-","-"],["1,3","-","-","9/5"],["1,4","-12/5","-3/5","-12/5"],["1,6","3/2","3/5","3/5"],["1,9","-27/10","-","-"],["1,11","18/5","-","-"],["2,5","9","-","-"],["2,8","-","9/2","-"],["2,9","-","-","-9"],["2,10","-15","-3/2","30"],["2,11","6","-3","-3"],["3,6","-","-","9/5"],["4,6","-","9/5","18/5"],["4,10","-","-","-9"],["4,11","-9/5","-","-"],["4,12","-","-9/10","-"],["5,10","9","-","-"],["6,12","3/2","12/5","6"],["8,12","-","9/8","-"],["9,11","-12/5","3","3"],["9,12","-3/2","-15/4","-6"],["10,12","-","9/8","-"]];
const pf=(M,I)=>I.length?I.slice(1).reduce((s,j,k)=>s+(k%2?-1n:1n)*M[I[0]][j]*pf(M,I.filter(a=>a!==I[0]&&a!==j)),0n):1n;
const inc=(M,i,j,x)=>{M[i][j]+=x;M[j][i]-=x;};
const lead=R.slice(0,6), tail=R.slice(6);
for(let k=1;k<=3;k++){
 const M=A.map(r=>r.map(x=>40n*BigInt(x))), N=A.map(r=>r.map(BigInt));
 const O=[];
 for(const row of tab)if(row[k]!=="-"){
  const [i,j]=row[0].split(",").map(Number),[a,b="1"]=row[k].split("/");
  inc(M,i,j,40n*BigInt(a)/BigInt(b));O.push(row[0]);
 }
 const Q=layers[k+3].flatMap(x=>lift(x.M,x.O,27,3-k).flat()).filter(x=>M.every((r,i)=>r.every((y,j)=>(y-40n*BigInt(x.M[i][j]))%81n===0n)));
 if(O.length!==16||Q.length!==1||M.some(r=>r.reduce((a,b)=>a+b,0n)!==0n)||
  pf(M,lead)!==[1740800n,70400n,1280000n][k-1]||
  tail.some((i,j)=>tail.slice(j+1).some(l=>pf(M,[...lead,i,l])!==0n)))throw Error("3-adic witness");
 const [a,b,c,t]=[[0,4,11,39n],[1,4,6,-39n],[0,2,9,39n]][k-1];
 for(const [i,j] of [[a,b],[b,c],[c,a]]){
  if(!O.includes([Math.min(i,j),Math.max(i,j)].join(",")))throw Error("off support");
  inc(N,i,j,t);
 }
 if(pf(N,R.slice(0,12))!==0n||pf(N,R.slice(0,10))%13n===0n)throw Error("13-adic witness");
}
```
