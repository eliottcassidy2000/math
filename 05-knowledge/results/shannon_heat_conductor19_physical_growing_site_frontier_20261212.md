# Conductor 19: the exact frontier in physical growing sites and visible mass

Fermat's [conductor-19 cubic frontier](https://github.com/eliottcassidy2000/math/commit/2a1f95f9e4f4ab085b41344df399029a3d13d354) prices the numerical lcm G of the growing species. The [physical-cost distinction](https://github.com/eliottcassidy2000/math/commit/f6298f598cee033da278c77a1a07434ffc826dab) suggests pricing the sum of their sizes instead. Here that means the number of growing sites in one synchronized replication round (one block of each occupied growing size), not the total number of growing sites at the heat limit.

**The exact Pareto frontier is**
```
 growing sites/round    visible fixed sites     realizing G       normalized weight
 15                    5985                    105               105
 18                    4389                    77                77
 26                    3591                    1155              63
 43                    2166                    19635             38
```
In particular the two lcm-optimal solutions are not the physical frontier. The smaller lcm G=49 costs 49 growing sites per round and 2793 visible sites, so it is dominated by the mass-optimal G=19635, physically realized by growing sizes 3,5,7,11,17 totaling just 43.

## Exact cost of realizing an lcm

For any odd G, the least sum of growing block sizes that realizes it is
```
s(G)=sum_(q^a || G) q^a .
```
Split any growing size with multiple prime-power factors into those factors; for each such mixed size the sum of its odd coprime factors is less than their product. In the split list remove duplicate and nonmaximal powers for each prime. This can only lower the cost and preserves G. Conversely the maximal prime powers themselves realize that lcm.

For the target cubic field it suffices to consider reduced conductor 19 and one occupied signed orbit: [prime-conductor projection](https://github.com/eliottcassidy2000/math/commit/d326edeceb2f227cfe0c77273d000585d098e24f) improves the visible mass while preserving G. Any 19-part of G can then be dropped, dividing the retained sizes by the same power of 19; this cannot increase either cost. Thus the two costs on the frontier are s(G) and 57 times the least common semigroup weight supported by divisors of G in one signed coset. The three cosets are {1,7,8}, {2,3,5}, {4,6,9}, using the smaller signed residue label (the physical divisors themselves are odd).

## Exact finite enumeration

The prior global visible minimum is 2166, attained with s(G)=43. Thus any candidate costing more than 43 physical sites per round is dominated. Enumerate all finite sets with one maximal power per odd prime other than 19 and sum at most 43, including the empty set. Exactly 146 sets occur. For each G and each signed coset, collect the divisors of G in its three classes. A coset missing a class is impossible; otherwise the lcm of three witnessing divisors gives a finite search cap for its common sum. An ordinary unbounded addition DP then obtains the exact least common weight. There are 77 feasible filters in the cutoff. Sorting by s(G) and retaining strict improvements of visible mass gives the four rows above.

Witnesses below list the three multisets of original size multipliers u; a term u means one fixed block of original size 19u. Each row's three sums equal the common normalized weight.
```
G=105:   5 copies of 21  | 3 copies of 35 | 21 copies of 5
G=77:    1 copy of 77    | 11 copies of 7 | 7 copies of 11
G=1155:  3 copies of 21  | 21 copies of 3 | 6 copies of 5 + one 33
G=19635: 17 + 21         | 3 + 35        | 5 + 33
```

Replay (native JavaScript):
```js
const p=19, P=[3,5,7,11,13,17,23,29,31,37,41,43];
const sig=u=>Math.min(u%p,p-u%p), B=[[1,7,8],[2,3,5],[4,6,9]];
const gcd=(a,b)=>b?gcd(b,a%b):a;
let total=0, rows=[];
function scan(j,s,G,divs){
 if(j===P.length){
   total++;
   const sets=B.map(cs=>cs.map(c=>divs.filter(u=>sig(u)===c)));
   let cap=Infinity;
   for(const l of sets) if(l.every(x=>x.length))
     cap=Math.min(cap,l.reduce((r,x)=>{const u=Math.min(...x);return r*u/gcd(r,u);},1));
   if(!Number.isFinite(cap))return;
   const dp=Array.from({length:10},()=>new Uint8Array(cap+1)); dp.forEach(r=>r[0]=1);
   for(const u of divs){let r=dp[sig(u)];for(let w=u;w<=cap;w++)r[w]|=r[w-u];}
   for(let w=1;w<=cap;w++)if(B.some(cs=>cs.every(c=>dp[c][w]))){rows.push([s,G,w]);break;}
   return;
 }
 scan(j+1,s,G,divs);
 const q=P[j],next=divs.slice();
 for(let v=q;v+s<=43;v*=q){next.push(...divs.map(u=>u*v));scan(j+1,s+v,G*v,next);}
}
scan(0,0,1,[1]);
rows.sort((a,b)=>a[0]-b[0]||a[2]-b[2]);
let best=Infinity;
const front=rows.filter(x=>x[2]<best?(best=x[2],true):false);
if(total!==146||rows.length!==77||JSON.stringify(front)!=="[[15,105,105],[18,77,77],[26,1155,63],[43,19635,38]]")throw Error("frontier");
console.log(total,rows.length,front);
```
