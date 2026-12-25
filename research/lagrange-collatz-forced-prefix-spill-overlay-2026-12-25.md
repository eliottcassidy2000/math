# A forced-prefix spill overlay for the ordinary Collatz ledger

2026-12-25. The 35 explicit low-reserve classes, with the 12 deeper replacements and the separately counted (3,2) class, can each carry their own exact bank of named later roots. Using every eligible root before the full class's first unfixed parity lowers the upper density of undispatched odd-start profiles to **0.7195643941%**. This is conditional least-counterexample exclusion, not a density of divergence.

Inputs: [35-class ledger](https://github.com/eliottcassidy2000/each-problem/commit/18112f7399e83d27e3c26f9044f63f5335302afb), [deeper replacements and direct depth-28 bank](https://github.com/eliottcassidy2000/each-problem/commit/643a538dead323320cafb6f6faf22a14ecedbd4a), [first two forward roots](https://app.slack.com/archives/C0CR5PHT4LR/p1798182477583949), and [the fourth-root construction](https://github.com/eliottcassidy2000/each-problem/commit/5a3c46bdb96819dbfdb6a259cb8c0af39c277701). We take one union, not a sum of separate root gains. Roots beyond four are genuinely necessary for some new named joins.

## Affine replay

For a class use n=2^(m+1)q−1, q=q0 mod 2^(v+1). Follow its forced shortcut prefix, storing x=(3^p n+b)/2^s. A next parity is uniform exactly when the coefficient of the class parameter in x is even. Then an odd step sends (p,b) to (p+1,3b+2^s) and an even step leaves (p,b) fixed; always advance s by one. At s>2 retain the sites congruent to 2 mod 3, including the first varying-parity site as an endpoint if it was produced by a fixed step. Sites 1 mod 3 only have the even predecessor, so skipping them loses no new witness over the preceding root (and ignoring any site would in any case only weaken this upper bound).

From each named root, the inverse word of length h with k odd inverses gives w=(2^h x−B)/3^k. Append an even inverse by B↦2B or an odd inverse by B↦2B+3^k, increasing k only in the latter case. Set C=2^s B−2^h b. The ternary condition is 2^h·3^p n≡C mod 3^k; the dyadic denominator was already cleared by the literal forward prefix. If C is nonzero modulo 3^min(k,p), prune. At strict slope crossing 2^h·3^p<2^s·3^k, solve n≡2^(−h)(C/3^p) mod 3^(k−p) when k>p; for k≤p the successful divisibility test imposes no ternary restriction. Final integrality implies all earlier odd divisions, since every suffix numerator correction is divisible by the earlier ternary denominator. On a retained cylinder the affine slope lies strictly between zero and one; for all sufficiently large n the witness is positive and smaller, and positivity of the final inverse site ensures every intermediate is positive. There are only finitely many rays and cutoffs, so these cutoffs do not change the density. Stop on a crossing since all further certificates there are contained in an already covered ray. Prune when even the entire remaining horizon of odd inverses cannot cross.

Example: (m,v)=(2,2), n≡39 mod 64 and n≡807 mod 19683, has T^5(n)=(81n+73)/32 and w=(16384n−14595)/19683 reaching it in 19 steps. The reverse word is EEOOOOEOEEOOOEOOOOO. At n=807, the root is 2045 and w=671. A literal 28-edge inverse check at roots 0 through 4 finds no smaller seed there: the respective roots are 807,1211,1817,2726,1363. This is a witness of the extra root's contribution to the named early bank, not a claim that this integer survives the whole dyadic compiler.

## Weighted conditional density

The initial root-0/1/2 bank plus the n=2 mod 3 gate has 185959727 addresses at ternary depth 18. For example the (1,2) class gets 197105372 addresses and the (2,2) class gets 197094851. Deduplicate by ternary prefixes at each class. Weight the increment by that class's own dyadic residual (including the correct old half-gate), conditional on n≠2 mod 3. On these classes all gates other than the original ternary filter and the separately restored (3,2) n=4 mod 9 deduction are dyadic. CRT justifies the factor 3/2 on unconditional ternary increments. This reproduces the mod-16 partition totals 6257606656, 5811224576, 18430551040 over 3·2^40 at residues 11,7,15, but keeps the finer classes instead of replacing their individual roots by a common list. The remaining tail gets only the first three roots, as before.

The total extra reduction above the root-0/1/2 bound is 286210796946062336/(2^41·3^18), about 0.00033594920 of odd starts. This replaces, rather than adds to, the same classes' previous fourth-root reduction. The result is 115798184754120061653887540311002770407601/16092817503733813947007961914233236647575552.

```js
const rows=[[1,2,1,7,10422,5215],[2,2,1,5,15458,7737],[4,2,0,5,38794,19397],[2,4,1,9,12082,6045],[5,2,0,7,50032,25016],[3,4,1,3,17328,8672],[4,4,0,1,32252,16126],[5,3,0,3,9206,4603],[6,2,0,5,61766,30883],[5,4,0,11,40454,20227],[6,3,0,1,15718,7859],[7,2,0,7,69546,34773],[3,6,1,83,12782,6399],[4,6,0,113,23536,11768],[5,5,0,27,5366,2683],[6,4,0,25,51594,25797],[7,3,0,11,23536,11768],[8,2,0,5,79632,39816],[5,6,0,123,33718,16859],[6,5,0,9,9838,4919],[7,4,0,19,62932,31466],[8,3,0,9,31796,15898],[9,2,0,7,90002,45001],[3,8,1,275,9830,4919],[6,6,0,41,44536,22268],[7,5,0,3,18030,9015],[8,4,0,17,74240,37120],[9,3,0,3,42790,21395],[10,2,0,5,99322,49661],[4,8,1,433,14530,7273],[5,8,0,315,27250,13625],[6,7,0,233,6512,3256],[7,6,0,99,56960,28480],[8,5,0,1,27250,13625],[9,4,0,27,85584,42792]];
const report=((rows)=>{
const H=28,Z=65,P=Array.from({length:Z},(_,i)=>3n**BigInt(i)),Q=P.map((_,i)=>2n**BigInt(i)), PN=P.map(Number);
const INV=P.map(d=>{let a=[];for(let j=0,z=1n;j<Z;j++,z=z*((d+1n)/2n)%d)a.push(z);return a;});
const cache=new Map();
function bank(p,s,b){
 const key=[p,s,b].join(",");if(cache.has(key))return cache.get(key);
 let raw=[];function rec(h,k,B){
  let C=Q[s]*B-Q[h]*b;
  if(C%P[Math.min(p,k)])return;
  if(Q[h]*P[p]<Q[s]*P[k]){
   let d=k-p;if(d<=0){raw.push([0,0]);return}
   let r=(C/P[p])*INV[d][h]%P[d];if(r<0)r+=P[d];
   raw.push([d,Number(r)]);return;
  }
  if(h===H||Q[H]*P[p]>=Q[s]*P[k+H-h])return;
  rec(h+1,k,2n*B);rec(h+1,k+1,2n*B+P[k]);
 }rec(0,0,0n);cache.set(key,raw);return raw;
}
function census(list){
 const seen=P.map(()=>new Set());for(const l of list)for(const [d,r] of l)seen[d].add(r);
 const hist=[];let sum=0n,m=0;for(let d=0;d<Z;d++){const set=seen[d];for(const r of set)for(let i=0;i<d;i++)if(seen[i].has(r%PN[i])){set.delete(r);break}
 if(set.size){sum=sum*P[d-m]+BigInt(set.size);m=d;hist.push([d,set.size]);}}
 return {n:String(sum),m,hist};
}
let base=[[[1,2]],bank(0,0,0n),bank(1,1,1n),bank(2,2,5n)];
let expected=census(base);
if(expected.n!=="185959727"||expected.m!==18)throw Error(JSON.stringify(expected));
rows.push([3,2,0,7]);
let result=[];for(const [m,v,_,q0] of rows){
 let n=Q[m+1]*BigInt(q0)-1n,A=Q[m+v+2],s=0,p=0,b=0n, add=[], sites=[];
 while(s<Z-2 && (A*P[p])%Q[s+1]===0n){
  let z=(P[p]*n+b)/Q[s], odd=z%2n===1n;
  if(odd){b=3n*b+Q[s];p++}s++;
  if(s>2&&b%3n===2n*Q[s]%3n){sites.push([s,p,String(b)]);add.push(bank(p,s,b))}
 }
 const all=census([...base,...add]);result.push({m,v,all,sites});
}
return {H,base:expected,result};
})(rows);
const deep=[[1,2,22,381934],[2,2,22,576486],[4,2,20,443498],[5,2,20,583640],[6,2,20,733506],[2,4,20,132892],[7,2,20,899332],[3,4,20,193548],[4,4,20,359954],[5,4,20,495926],[8,2,20,1030460],[6,4,20,624538]];
const P=3n**18n, N=BigInt(report.base.n), den=2n*(1n<<40n)*P;
let delta=0n;
for (const [m,v,,q0,bad] of rows){
  const row=deep.find(x=>x[0]===m&&x[1]===v);
  const [D,R]=row?row.slice(2):[16,bad];
  const weight=m===3&&v===2?1004790n<<12n:BigInt(R)<<BigInt(40-m-v-D-1);
  const cell=report.result.find(x=>x.m===m&&x.v===v).all;
  delta+=weight*(BigInt(cell.n)*3n**BigInt(18-cell.m)-N);
}
if(delta!==286210796946062336n)throw Error("weighted intersection");
const p=1177343223137756170655170526462005n,q=124615124604835863084731911901282304n;
const b=1004790n,c=6n*96n*8388608n,B=2n*P;
const num=(p*c+b*q)*(B-3n*(N-P/3n))*den-delta*q*c*B;
const dnm=q*c*B*den;
function gcd(a,b){return b?gcd(b,a%b):a}
const g=gcd(num,dnm);
console.log({delta:String(delta),bound:[String(num/g),String(dnm/g)]});

```
