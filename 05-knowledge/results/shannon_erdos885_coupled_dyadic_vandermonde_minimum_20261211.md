# Exact coupled 2-adic Vandermonde price for the five-by-five factor-difference grid

In the [Erdős 885](https://www.erdosproblems.com/885) formulation put x_i=4N_i and y_j=d_j², i,j=0,...,4. Suppose each x_i+y_j is a square in Z_2. The axes have distinct nodes and V_x,V_y are their Vandermonde products. Then
`
v2(V_x V_y) ≥ 70.
`
This is exact for the **coupled** local square conditions, with or without mixed parity among the differences. The separate, uncoupled minima v2(V_x)≥25 and v2(V_y)≥11 only gave 36. This is strictly a local bound; the witnesses need not be squares over Z, and no new global existence claim follows.

## Certificate at precision eight

Let v_L(x,y)=min(L,v2(x−y)); equal residues are assigned cost L. Enumerate every multiset of five square residues y modulo 256, not just subsets: repetitions can represent distinct higher lifts. Intersect the five masks of rows x=4N whose sums with those entries are all square residues. For the row contribution, find the exact minimum truncated valuation over multisets of five allowed rows. Split the allowed mask by low binary digits: at each branch, allocating a nodes left and b nodes right contributes binom(a,2)+binom(b,2) to the next digit, and at the leaves all occupancies are allowed in a nonempty cell, with no charge for finer digits. Add 20 because of the factor 4 in x. This computes a lower bound for actual squares without discarding any higher-lift possibilities.

The minimum clipped totals by number of odd differences 0 through 5 are (104,87,74,69,71,70). Every clipped 69 packet has three odd columns; the two even square residues coincide modulo 256 and their shared residue is in {0,16,64,144}. Its row cost is 51, its column cost 18. Consequently any actual valuation below 70 must equal 69 and have v2(y_even,1−y_even,0)=8 exactly; an additional digit would already suffice.

## Why the lone low clipped packet cannot lift

Since an odd d is present, x≡0 mod 8 on every row. Since an even column is present, use mod 16: its y is 0 or 4 mod 16, and adding 8 cannot be a square. Thus x≡0 mod 16. In the clipped 69 packet the two even columns are both divisible by 16. Shift and scale the row axis by A_i=(x_i+y_even,0)/16. All A_i and A_i+Δ are 2-adic squares where Δ=(y_even,1−y_even,0)/16 has valuation 4. No A_i may have valuation 2: dividing A_i+Δ by 4 would produce a unit 5 mod 8. Therefore each A_i is either 1 mod 8 or 0 mod 16. For a split with a odd values and 5−a even values, the Vandermonde then has valuation at least
`
3 binom(a,2)+4 binom(5−a,2) ≥ 13.
`
The scaled rows would need valuation 51−40=11, contradiction.

## Attainment

For a mixed witness choose x=(32,64,96,128,160) and y=(1,9,25,4,36). The odd sums are 1 mod 8; the even sums divided by 4 are 1 mod 8. The row cost is 55, the column cost 15. All N_i are positive integers and all d_j are distinct integer roots of the y_j. For an all-odd witness take x=(8,16,24,32,40), and choose five odd d whose squares have (d²−1)/8 congruent to 0,1,2,3,4 mod 8, using the unit isometry on one odd root rail. The costs are 35 and 35, and the sums are all 1 mod 8.

## Exact replay

The code lists the six minima and asserts all sub-70 packets have the sole form handled above.
```js
function run(L){
 const M=1<<L, sq=[...new Set(Array.from({length:M},(_,i)=>i*i%M))].sort((a,b)=>a-b),R=M/4;
 const yes=new Set(sq), col=sq.map(y=>Array.from({length:R},(_,i)=>yes.has((4*i+y)%M)?1n<<BigInt(i):0n).reduce((a,b)=>a|b,0n));
 const full=(1n<<BigInt(R))-1n, bin=n=>n*(n-1)/2, N=5;
 const v=(a,b)=>{let c=(a-b+M)%M;if(!c)return L;let k=0;for(;c%2===0;c/=2)k++;return k;};
 const cache=new Map(),dist=sq.map(a=>sq.map(b=>v(a,b)));
 function rows(mask){
  if(cache.has(mask))return cache.get(mask);
  function leaf(j,a){
   if(j===L-2)return mask>>BigInt(a)&1n?Array.from({length:N+1},(_,n)=>0):[0,...Array(N).fill(Infinity)];
   const U=leaf(j+1,a),V=leaf(j+1,a+(1<<j));
   return Array.from({length:N+1},(_,n)=>Math.min(...Array.from({length:n+1},(_,k)=>U[k]+V[n-k]+bin(k)+bin(n-k))));
  }
  const z=mask?20+leaf(0,0)[N]:Infinity;cache.set(mask,z);return z;
 }
 const ans={},tmp=[];let cnt=0;
 function dfs(i,c,mask){
  if(tmp.length===N){
   cnt++;const par=tmp.reduce((a,b)=>a+(sq[b]%2),0);const d=rows(mask);const z=c+d;
   if(z<70){const ey=tmp.map(j=>sq[j]).filter(v=>!(v%2));if(z!==69||par!==3||d!==51||c!==18||ey[0]!==ey[1]||![0,16,64,144].includes(ey[0]))throw Error('new low packet');}const e=ans[par];if(!e||z<e[0])ans[par]=[z,c,d,tmp.map(j=>sq[j]),String(mask),1];else if(z===e[0])e[5]++;
   return;
  }
  for(let j=i;j<sq.length;j++){const w=mask&col[j];if(!w)continue;
   const next=c+tmp.reduce((s,k)=>s+dist[j][k],0);tmp.push(j);dfs(j,next,w);tmp.pop();
  }
 }
 dfs(0,0,full);return {L,s:sq.length,ans,cnt,cache:cache.size};
}
const r=run(8);
if(JSON.stringify(Object.values(r.ans).map(a=>a[0]))!=="[104,87,74,69,71,70]")throw Error("minima");
console.log(r);
```
