# Full Sudan-style list thresholds on the Sudoku stack shadow

In [Euler's 81-probe cap](https://github.com/eliottcassidy2000/math/blob/18a3e26546e2041741faaa532626641a4e09f3be/research/sudoku-stack-fixed-distinct-gauges-all-distances.md), the complete bank distinguishes any pair in at least 36 positions. The closest-pair graph is **14 disjoint copies of \(K_{3,3}\)** with 259 isolated states. Consequently, the physical no-reread cap of 17 arbitrary wrong answers for unique reconstruction is also an *adaptive* cap: choose one closest pair and, on its 36 disagreeing gauges, split the answers between the two, 18 each. The same full transcript is legal for both states, so any adaptive subquery protocol also sees an ambiguous transcript. This extends to errors and flagged erasures: the exact feasible condition for unique reconstruction, fixed or adaptive with no rereads, is \(2e+z\le35\). Erase up to \(z\) of those 36 disagreeing coordinates, and split any that remain, for necessity; use the full code for sufficiency.

A different count governs list reconstruction. With all 81 distinct probes, the first radius that can contain **three possible stack shadows is 27**. At each of radii 18 through 26 the worst list size is exactly two, even though unique decoding already fails.

## Local collision factors

In one named column, classify a residue fiber's two values as equal clean, equal active, clean-to-active (either direction), or a change of active color. The four report identifications are identity, simultaneous complement, reflection in the first two bit pairs, and their product. In any changed fiber the marker is forced to be the XOR displacement. With this marker, a change of active colors exchanges the two labels swapped by reflection; a clean-to-active change exchanges zero and the partner, swapped by reflection followed by complement. Hence the number of the 27 gauges giving a column collision is as follows.

- If the whole column is equal: 27.
- If the third fiber is equal and the column changes: the only possibility is reflection. Every change must be between active colors in the first two fibers; each unchanged active fiber in those two fixes its marker, while an unchanged clean fiber and the third fiber each contribute three choices.
- If the third fiber changes and both first fibers change, simultaneous complement contributes exactly one gauge. Any further identification uses the same forced gauge. If at least one first fiber is unchanged, only the product of reflection and complement can work: every changed first fiber must be a clean-to-active change and every unchanged first fiber must be active with two marker choices.

A distinct stack changes at least two columns; every changed column collides in at most nine gauges. For equality in total distance 36, exactly two columns change, with nine collisions in each. The formula then forces a transposition of a single one of the first two fibers while the other first fiber is clean. The third fiber is arbitrary and common. For each of two choices of changed fiber and seven choices of common third fiber, the six active permutations are joined by transpositions, giving \(K_{3,3}\). This classifies all closest pairs without enumeration.

## Sharp first three-list radius

For a triple of codewords, let \(H_1\) count columns of the full report where two symbols agree and one differs, and \(H_2\) where all three differ (these columns are queries, not physical Sudoku columns). For every received word the sum of its three Hamming distances is at least \(H_1+2H_2\). Also its maximum distance is at least half the largest pair distance. If a triple fits a radius-26 ball all pair distances are at most 52. The exact replay verifies, with even the relaxed diameter bound 54, that the maximum of these two rounded lower bounds is never below 27. This proves the exclusion at 26. For attainment take two clean fibers and, in the middle fiber, the three permutations \(123,132,213\). Their pair distances are 36,36,54, and the per-query majority word is at distances 9,27,27. All queries in this witness have a majority symbol. A midpoint of a closest pair witnesses a two-element list at radius 18.

The first loop below checks the closed local collision formula at all 4096 column pairs and prints the full pair spectrum implicitly as an asserted histogram. The second checks all candidate triples of diameter at most 54; no report vector search is needed.

~~~js
const V=[[0,0,0],[1,2,3],[1,3,2],[2,1,3],[2,3,1],[3,1,2],[3,2,1]];
const S=[];
for(const a of V)for(const b of V)for(const c of V)
  S.push(a.map((v,i)=>v+4*b[i]+16*c[i]));
const R=m=>((m&1)<<1)|((m&2)>>1)|((m&4)<<1)|((m&8)>>1)|(m&48);
const q=m=>Math.min(m,m^63,R(m),R(m)^63);
const maps=[];
for(let a=1;a<=3;a++)for(let b=1;b<=3;b++)for(let c=1;c<=3;c++)
  maps.push(Array.from({length:64},(_,m)=>q([a,b,c].reduce((z,k,i)=>{
    const v=(m>>(2*i))&3;
    return z|((v===k?3:v===3?k:v)<<(2*i));
  },0))));
const Q=Array.from({length:81},(_,j)=>S.map(s=>maps[j%27][s[Math.floor(j/27)]]));

{

const F=(x,y)=>{
 const A=[0,1,2].map(i=>(x>>(2*i))&3),B=[0,1,2].map(i=>(y>>(2*i))&3);
 const changed=A.map((a,i)=>a!==B[i]),q=changed.slice(0,2).filter(Boolean).length;
 if(x===y)return 27;
 if(!changed[2]){
   if([0,1].some(i=>changed[i]&&!(A[i]&&B[i])))return 0;
   return 3**(1+[0,1].filter(i=>!changed[i]&&!A[i]).length);
 }
 if(q===2)return 1;
 if([0,1].some(i=>changed[i]?(A[i]&&B[i]):!A[i]))return 0;
 return 2**(2-q);
};
for(let a=0;a<64;a++)for(let b=0;b<64;b++){
 const brute=maps.filter(m=>m[a]===m[b]).length;if(brute!==F(a,b))throw [a,b,brute,F(a,b)];
}
const hist={},min=[];
for(let a=0;a<S.length;a++)for(let b=a+1;b<S.length;b++){
 const d=81-S[a].reduce((c,x,i)=>c+F(x,S[b][i]),0); hist[d]=(hist[d]??0)+1;if(d===36)min.push([a,b]);
}
if(JSON.stringify(hist)!=="{\"36\":126,\"46\":324,\"48\":1134,\"52\":324,\"54\":957,\"69\":432,\"72\":3708,\"73\":648,\"74\":1296,\"75\":3024,\"76\":2592,\"77\":12960,\"78\":11448,\"79\":10368,\"80\":2592,\"81\":6720}")throw Error("distance spectrum");

}
{

const neighbors=Array.from({length:343},()=>[]),D=Array.from({length:343},()=>Array(343).fill(0));
for(let i=0;i<343;i++)for(let j=i+1;j<343;j++)D[i][j]=D[j][i]=Q.filter(q=>q[i]!==q[j]).length;
function hist(v){const z=[0,0,0,0,0];for(const q of Q){const [a,b,c]=v.map(i=>q[i]);if(a===b&&b===c)continue;if(b===c)z[1]++;else if(a===c)z[2]++;else if(a===b)z[3]++;else z[4]++;}return z.slice(1);}

let m=81,by={}, witness;
for(let i=0;i<343;i++)for(let j=i+1;j<343;j++)if(D[i][j]<=54)
 for(let k=j+1;k<343;k++)if(D[i][k]<=54&&D[j][k]<=54){
  const h=hist([i,j,k]);
  const b=Math.max(Math.ceil(Math.max(D[i][j],D[i][k],D[j][k])/2),
                   Math.ceil((h[0]+h[1]+h[2]+2*h[3])/3));
  by[b]=(by[b]??0)+1;
  if(b<m){m=b;witness=[i,j,k,h];}
 }
if(JSON.stringify(by)!=='{"27":280,"30":972,"32":1944,"34":1944}'||
   JSON.stringify(witness)!=='[7,14,21,[9,27,27,0]]')throw Error('triple bound');
}
~~~

These are distances on the full unweighted 20-label report bank, not mod-27 pooled queries and not a Sudoku solver result.
