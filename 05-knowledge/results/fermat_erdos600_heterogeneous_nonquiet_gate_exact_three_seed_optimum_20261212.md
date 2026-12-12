# Arbitrary mixed prefix masks do not beat 223/729 with the three published seeds

**Proved for the specified bank and prefix architecture.** The [three-seed quiet-mask optimum](https://github.com/eliottcassidy2000/math/commit/0201e6d7488906dfeb942c69405f4752d438023b) survives *arbitrary undirected* masks varying by axis, including nonquiet masks after one endpoint stops being eligible. The exact depth-d gain is 8/27 + (7/729)(1−5^{−(d−1)}). This does not bound endpoint-dependent masks, new seeds, or the extremal problem #600.

## Exact switch ledger

The old graphs have unique old pages. Every inserted local edge already has six old pages, so any triangle with two inserted edges is fatal. Before the first axis where the mask contains at most one edge in each old triangle, both endpoints of a tested product edge can stay eligible. Thus all nonterminal gates up to and including that switching axis must be quiet: for any nonquiet marked edge its extra page gives a triangle through one local new edge, and that marked edge is the leg able to acquire a second new incidence at a later active axis. All earlier coordinates can pass two gate legs, by choosing independent old triangles with at least two marked sides. After a switch, two future new edges cannot occur together, because their two gate legs would have had to occur in one old triangle at the switch. Gates in this phase may therefore be any old edges consistent with the page budget. This is the same two-phase distinction as in [Hadamard's fixed-seed theorem](https://github.com/eliottcassidy2000/math/commit/ee203e51d5f0145f5de6d1a6368120585ed0ba5f), without the full-pressure assumption on the bank.

Write M for the one-live suffix charge bound (possible nonempty states 3,4,5). When both-live is possible its total bound is 5: each of the three seeds has an old edge with five added pages and those pages cannot disappear at later factors. For each old triangle enumerate its eight masks. Stay masks restrict to quiet contacts. A switch restricts to quiet contacts and at most one selected edge per old triangle. A one-live mask need not be quiet and need only respect the one-endpoint bound. In each case the outgoing left and right charges are x+M L and y+M R, with L and R the mask bits of the other triangle legs. Stay/switch also impose x+y+(5 if both pass; M if one passes; 0 otherwise)≤5. These maxima separate over old triangles since their edge sets partition the old edges. The switch child is one-live; the stay child is both-live. If a nominal stay actually chooses only singleton masks, it is still valid, since its stronger both-live suffix constraints suffice. The formulas are exact for optimizing actual gains, including that harmless overlap of choices. Nonactive coordinates can be omitted or padded by unrestricted old factors; the optimum is increasing in available depth.

## Compare the possible switched rewards

The replay computes every entry for the 180, 232 and 240 seeds. As a readable slice, the three rows per seed below are the child one-live bound 3,4,5; the rightmost three columns are maximum one-live mask sizes for root bounds 3,4,5.
```
seed  child M   switch size at root M'=5   one-live sizes
180      3              54                  198 342 666
180      4              54                    0 198 342
180      5              54                    0   0 198
232      3              17                    -   - 380
232      4              13                    -   - 219
232      5              11                    -   -  72
240      3              14                    -   - 374
240      4              11                    -   - 171
240      5               7                    -   -  67
```
The one-live gains U_3,U_4,U_5 are uniformly at most .30,.36,.50 respectively. Induct on depth: each option adds the seed's count plus mask size times a suffix bound, divided by 810; the table maps that box into itself. For example the largest numerator for the fifth state among the 180 options is at most 180+666*.30=379.8<405. The 232 and 240 options give at most 232+380*.30=346 and 240+374*.30=352.2.

The both-live bounds 3 and 4 therefore keep their quiet-only optimum W_d=(5/18)(1−5^{−d}): only the 180 seed can be first, its largest switch continuation bonus is 54*.36<162*(2/9), and any nonempty quiet suffix has W≥2/9. At root bound five, the switched 180 and 232 options are worse than the bare 240 reward, since 180+54*.50<240 and 232+max(17*.30,13*.36,11*.50)<240. The switched 240 option also loses to a 240 prefix with a cheaper quiet suffix: max(14*.30,11*.36,7*.50)<28*(2/9). At depth one the optimum is the bare 240 seed. Thus no switch wins at any depth, and Kaczynski's quiet recurrence gives the stated formula. Exact checks for all finite table entries and the first 50 depths accompany the all-depth argument.

## A simpler heterogeneous result at full one-endpoint pressure

For any ordered list of full-pressure seeds (each has maximum one-endpoint charge B−1, at common cap B) with optional omission, arbitrary masks also cannot beat the best **clean subsequence**, as follows. If a switch happens it costs at least two thirds of that axis's clean gate. At each later axis, one-live maximum q_i is at most (2m_i+c_i)/3, by the same triangle budget as in Hadamard's theorem: a positive charge bans continuation at its endpoint because a later active full-pressure seed can fill the whole cap. Define beta_i=c_i/m_i and alpha_i=j_i/m_i. Choose a random clean subsequence of that tail by retaining each axis independently with probability 1/3. Its expected gain is
```
(1/3) sum_i alpha_i product_(h<i) (2/3+beta_h/3),
```
at least one third of the best possible one-live gain in the given order. Some clean subsequence attains the expectation or more. Replace the switch mask by the full clean mask, gaining a factor at least three, and use that clean subsequence; this never reduces total gain. Omit an axis by using it as a wholly old spectator with no restriction on its old edge. As a corollary arbitrary ordered masks with optional omission cannot beat max_i j_i/(m_i−c_i) on such a bank. The low-pressure 180 seed is intentionally outside this shortcut; its mixed advantage is handled by the exact table above.

## Exact replay

The 232 and 240 edge lists are the previously published seeds, not new searches. Replays each base cap before constructing the mask ledger.

```js
const C232=[11,20,29,47,56,65,97,124,127,171,180,189,216,225,234,255,267,276,282,294,300,312,
 318,337,346,364,431,440,449,458,467,473,501,507,516,528,534,546,552,564,601,662,671,680,
 689,698,707,719,725,749,758,767,776,794,803,853,871,880,909,918,936,945,954,963,993,1014,
 1032,1038,1050,1111,1120,1129,1160,1169,1178,1187,1196,1202,1214,1239,1248,1254,1266,1272,1284,1315,1330,1333,
 1351,1360,1409,1418,1427,1436,1448,1454,1496,1505,1514,1523,1532,1567,1600,1656,1665,1674,1683,1692,1734,1752,
 1770,1776,1840,1849,1858,1898,1907,1916,1931,1943,1974,1986,1992,2004,2010,2022,2059,2077,2138,2147,2156,2165,
 2177,2183,2225,2234,2243,2252,2332,2385,2394,2403,2412,2421,2469,2481,2487,2499,2569,2587,2636,2660,2672,2715,
 2721,2733,2739,2751,2797,2876,2885,2894,2906,2912,2972,2981,2990,3058,3067,3076,3123,3132,3141,3150,3207,3219,
 3225,3237,3298,3374,3383,3401,3453,3459,3471,3477,3535,3538,3556,3623,3635,3641,3701,3719,3790,3861,3870,3879,
 3945,3963,4036,4045,4118,4130,4191,4197,4209,4291,4352,4364,4370,4439,4525,4599,4683,4695,4847,4859,4929,4935,
 5005,5014,5093,5099,5177,5263,5337,5421,5585,5667,5743,5831];
const C240=[11,20,29,38,47,56,65,74,97,127,148,171,180,189,216,225,234,255,267,276,294,300,312,337,346,352,364,431,440,449,458,473,485,501,507,516,528,534,546,552,564,592,601,616,662,671,680,689,698,707,719,725,749,758,776,785,794,803,853,871,880,889,909,936,954,963,993,1014,1032,1038,1050,1105,1111,1120,1129,1160,1169,1178,1187,1196,1202,1239,1248,1254,1266,1272,1284,1290,1315,1333,1351,1360,1369,1409,1418,1427,1436,1448,1454,1496,1505,1514,1523,1532,1567,1588,1656,1665,1674,1683,1692,1734,1752,1770,1776,1840,1849,1858,1898,1907,1925,1931,1943,1974,1986,2004,2010,2022,2056,2077,2089,2104,2138,2147,2156,2165,2177,2183,2225,2234,2243,2261,2332,2385,2394,2403,2412,2469,2481,2487,2499,2557,2569,2645,2660,2672,2715,2733,2739,2751,2806,2815,2833,2876,2885,2894,2906,2912,2963,2972,2981,2990,3046,3058,3067,3076,3132,3141,3150,3207,3219,3225,3237,3298,3308,3374,3383,3401,3453,3459,3471,3477,3529,3538,3547,3556,3623,3635,3641,3701,3719,3855,3861,3870,3879,3955,3957,3963,4033,4042,4112,4118,4191,4197,4209,4282,4352,4364,4370,4439,4525,4534,4599,4683,4695,4847,4859,4929,4935,5005,5014,5093,5099,5177,5260,5421,5585,5667,5743,5831];
const N=81,V=Array.from({length:N},(_,i)=>Array.from({length:4},(_,j)=>Math.floor(i/3**j)%3));
const A=V.map((x,i)=>V.map((y,j)=>{const d=x.map((v,k)=>v-y[k]);return i!==j&&(d[0]*d[1]+d[2]**2+d[3]**2)%3===0;}));
const C180=[],tri=[];
for(let i=0;i<N;i++)for(let j=i+1;j<N;j++){
 if(i%9===j%9&&(((15>>Math.floor(i/9))^(15>>Math.floor(j/9)))&1))C180.push(N*i+j);
 if(A[i][j])for(let k=j+1;k<N;k++)if(A[i][k]&&A[j][k])tri.push([i,j,k]);
}
const codes=[C180,C232,C240], key=(u,v)=>N*Math.min(u,v)+Math.max(u,v);
const tables=codes.map(S=>{
 const E=new Set(S),charge=(u,v)=>A[v].reduce((z,a,k)=>z+Number(a&&E.has(key(u,k))),0);
 for(let i=0;i<N;i++)for(let j=i+1;j<N;j++)if(A[i][j]||E.has(key(i,j))){
  let cnt=0,orig=0;
  for(let w=0;w<N;w++){orig+=Number(A[i][w]&&A[j][w]);cnt+=Number((A[i][w]||E.has(key(i,w)))&&(A[j][w]||E.has(key(j,w))));}
  if(E.has(key(i,j))?(orig!==6||cnt!==6):(orig!==1||cnt>6))throw Error("seed cap");
 }
 return tri.map(T=>T.map((_,i)=>[charge(T[(i+1)%3],T[(i+2)%3]),charge(T[(i+2)%3],T[(i+1)%3])]));
});
function gate(table,mode,m,mp){
 let size=0;
 for(const T of table){let best=-1;
 for(let mask=0;mask<8;mask++){
 if(mode==="switch"&&(mask&(mask-1)))continue;
 let n=0,ok=true;
 for(let j=0;j<3;j++){
 let k=mask>>j&1,l=mask>>((j+2)%3)&1,r=mask>>((j+1)%3)&1,[x,y]=T[j];n+=k;
 if(mode!=="one"&&k&&x+y)ok=false;
 if(x+l*m>mp||y+r*m>mp)ok=false;
 if(mode!=="one"&&x+y+(l+r===2?5:l+r===1?m:0)>5)ok=false;
 }
 if(ok)best=Math.max(best,n);
 }
 if(best<0)return -1;size+=best;
 }
 return size;
}
const modes=["stay","switch","one"],Ms=[3,4,5];
const sizes=codes.map((_,k)=>modes.map(mode=>Ms.map(m=>Ms.map(mp=>gate(tables[k],mode,m,mp)))));
const expected=[[[[162,162,162],[0,162,162],[0,0,162]],[[54,54,54],[0,54,54],[0,0,54]],[[198,342,666],[0,198,342],[0,0,198]]],[[[-1,-1,39],[-1,-1,35],[-1,-1,33]],[[-1,-1,17],[-1,-1,13],[-1,-1,11]],[[-1,-1,380],[-1,-1,219],[-1,-1,72]]],[[[-1,-1,28],[-1,-1,25],[-1,-1,21]],[[-1,-1,14],[-1,-1,11],[-1,-1,7]],[[-1,-1,374],[-1,-1,171],[-1,-1,67]]]];
if(JSON.stringify(sizes)!==JSON.stringify(expected))throw Error("mask table");
const max=(a,b)=>a>b?a:b;
let F=[0n,0n,0n],U=F.slice(),pow=1n,W=0n;
for(let n=1;n<=50;n++){
 const v=[0n,0n,0n],w=[0n,0n,0n];
 for(let k=0;k<3;k++)for(let child=0;child<3;child++)for(let p=0;p<3;p++)for(let i=0;i<3;i++){
  const b=sizes[k][i][child][p];if(b<0)continue;
  const value=BigInt(codes[k].length)*pow+BigInt(b)*(i===0?F[child]:U[child]);
  if(i===2)v[p]=max(v[p],value);else w[p]=max(w[p],value);
 }
 const target=240n*pow+28n*W;
 W=180n*pow+162n*W;F=w;U=v;pow*=810n;
 if(F[0]!==W||F[1]!==W||F[2]!==target)throw Error("optimum");
}
console.log({triangles:tri.length,tableEntries:81,depths:50});

```
