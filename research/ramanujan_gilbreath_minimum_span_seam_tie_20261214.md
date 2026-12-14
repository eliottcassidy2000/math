# Exact seam-retention range at minimum span on a growing wheel

Start with fixed half-gaps 6,6 and a positive seam divisible by 3. A seam is untouched exactly when the next motif head lies 15 units away. The [growing-wheel length theorem](https://github.com/eliottcassidy2000/math/commit/21d98c5b7705be329ef7731f11c98410db63d3d0) optimizes average span and puts the common leading order of seam retention at log(y)^(-3). We calculate its exact minimum and maximum **at that same span**, and the first nonzero gap between them.

## Eight heads suffice for both objectives

On a fixed phase modulo 3, enumerate legal heads for 5 and 7, with head offsets A={0,6,12}. In the first phase they occur in the block 31+B modulo 105, and in the second phase in 101+B (allowed to wrap), where B={0,15,21,30,36,45,51,66}. The gap to the next block is 39, so neither a spacing violation (less than 15) nor an untouched seam (equal to 15) crosses a block boundary. There are no additional constraints between blocks. Larger primes only erase heads from these blocks.

For a live subset S of B choose a subset T of S with consecutive spacings at least 15. Let h(S) be the maximum cardinality; let l(S),u(S) be the minimum and maximum number of consecutive spacings equal to 15 among the h(S)-element selections. Since blocks do not interact, cardinality is optimized by choosing h in each and seam retention independently optimized by choosing l or u there. Write H,L,U for the three per-block averages over one larger wheel period. The minimum span is 105/H, with attainable minimum and maximum untouched fractions L/H and U/H. Exact choices can be repeated periodically. For an arbitrary asymptotically span-minimal tape only a vanishing fraction of blocks can be deficient in head count, so the same extrema bound its limiting seam fraction. Any intermediate fraction can be attained by taking the lower and upper policy on full wheel periods in the desired proportions.

## Exact CRT formula and leading split

For V⊆B let F_V be the union of t+A over t∈V. Define R(F)=product over primes 11≤p≤y of [1−|F mod p|/p]. This is exactly the probability all heads V survive when the block is chosen uniformly from the period, by CRT on its index (105 is invertible at these primes). For any f=h,l,u put c_f(V)=sum over W⊆V of (−1)^(|V|−|W|) f(W). Boolean inversion gives the exact per-block average sum_V c_f(V) R(F_V). Translation and reflection preserve R.

The grouped coefficients for H begin with 8R(A). Both L and U begin with 6R({0,6,12,15,21,27}). The difference U−L has no term with fewer than seven offsets. At size seven the only group is +6R({0,6,12,15,21,27,33}); all other terms have at least eight offsets. These finite assertions are checked by the replay below, which enumerates 256 masks and all submasks, then groups equal sets up to translation and reflection. For the seven-offset assertion one can inspect the six masks (zero-based binary integers 7,22,26,88,104,224): each is a three-head wedge with an available untouched pair, but another same-cardinality selection loses it. Each contributes one unit to the spread. Their seven-offset sets are translates or reflections of one another.

For any fixed nonempty set of k distinct offsets, R(F) is either eventually zero or asymptotic to a positive multiple of log(y)^(-k), by [Mertens' product theorem](https://geodesic.mathdoc.fr/item/JRAM_1874__78/) and the convergent local correction outside the finitely many collision primes. The named seven-offset set cannot exhaust any prime at or above 11. Hence
```
(U−L)/H = (6 R({0,6,12,15,21,27,33}) + O(log(y)^(-8))) / H
        = Θ(log(y)^(-4)).
```
The extra freedom is one logarithmic order smaller than the common leading retention fraction. On the wheel through 7, both optima are 3/5. Through 11, the two fractions are already different: 7/41 and 20/41. Direct CRT-period checks through 17 scan 5,172 blocks across both phases.

The [periodic hot-edge proof](https://github.com/eliottcassidy2000/math/commit/41064a7943b95702327abe21c2e3a10fe48b330c) applies to both period-Q optimizers: circumference is odd, so some seam is odd, and the divided parity has all its ones in a single motif class. Thus the two exact extrema already have hot periodic examples, without an extra-span surgery. This is a model with finite local-prime tests, not consecutive prime realization.

## Replay

```js
const marks=[0,15,21,30,36,45,51,66], A=[0,6,12];
const C=[],P=[],z=[[],[],[]];const pc=x=>x?1+pc(x&(x-1)):0;
for(let u=0;u<256;u++){
 let h=-1,lo=Infinity,hi=-Infinity;
 for(let s=u;;s=(s-1)&u){
  const T=marks.filter((_,i)=>s>>i&1), g=T.slice(1).map((x,i)=>x-T[i]);
  if(g.every(d=>d>=15)){
   const k=g.filter(d=>d===15).length;
   if(T.length>h){h=T.length;lo=k;hi=k;}
   else if(T.length===h){lo=Math.min(lo,k);hi=Math.max(hi,k);}
  }
  if(!s)break;
 }
 C[u]=[h,lo,hi];
 const F=[...new Set(marks.filter((_,i)=>u>>i&1).flatMap(t=>A.map(a=>a+t)))].sort((a,b)=>a-b);
 P[u]=F;
}
for(let u=0;u<256;u++)for(let f=0;f<3;f++){
 let c=0;for(let s=u;;s=(s-1)&u){c+=(-1)**pc(u^s)*C[s][f];if(!s)break;}
 z[f].push(c);
}

const expected=[[7,5,3,3],[11,41,7,20],[13,437,59,158],[17,6331,721,1850]];
const ps=[11,13,17];
for(const [y,...E] of expected){
 const bank=ps.filter(p=>p<=y), M=bank.reduce((a,b)=>a*b,1);
 for(const base of [31,101]){
  const totals=[0,0,0];
  for(let k=0;k<M;k++){
   let u=0;for(let i=0;i<8;i++)if(A.every(a=>bank.every(p=>(base+105*k+marks[i]+a)%p)))u|=1<<i;
   for(let f=0;f<3;f++)totals[f]+=C[u][f];
  }
  if(String(totals)!==String(E))throw Error('direct block census');
 }
 for(let f=0;f<3;f++){
  const sum=z[f].reduce((s,c,u)=>s+c*bank.reduce((t,p)=>t*(p-new Set(P[u].map(x=>x%p)).size),1),0);
  if(sum!==E[f])throw Error('product replay');
 }
}
const grouped=new Map();
for(let u=0;u<256;u++){
 const F=P[u].map(x=>x-P[u][0]),G=F.map(x=>F.at(-1)-x).reverse();
 const key=[F.join(','),G.join(',')].sort()[0],v=grouped.get(key)??[0,0,0];
 z.forEach((row,i)=>v[i]+=row[u]);grouped.set(key,v);
}
const early=[...grouped].filter(([k,v])=>k&&k.split(',').length<=7&&v[1]!==v[2]);
if(JSON.stringify(early)!==JSON.stringify([['0,6,12,15,21,27,33',[0,-6,0]]]))throw Error('leading spread');
console.log(expected,early);

```
