# Exact anchored capacity for the sheet-swapping divisor fold

**Proved, fixed-row Erdős–Straus certificate.** The [across-fold atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/cross-fold-seams/README.md) distinguishes retained locations from occupancy. The [four-vertex dynamic program](https://github.com/eliottcassidy2000/math/commit/1e8fc2e65f5676530df816e40502ad5edbe82f5e) handles both complement actions. [The closed sheet-preserving formula](https://github.com/eliottcassidy2000/math/commit/dff5a4f00508d14cfa5f51a43b2038cb7d483d2f) does not cover the sheet swap. Here the swapped case reduces to a path with an exact count of blank slots.

## Formula

Consider sheets b∈{0,1} over C_t. Cross-sheet edges join indices at circular distance at most h≥1. The complement involution is (i,b)↦(k−i,1−b). A complement-closed set is determined by the set S of indices selected on sheet zero; on sheet one the indices are k−S. From any anchor on sheet one bring its reflected index to sheet zero and include it among the required indices there.

For an index i put z=(2i−k) mod 2t, d=min(z,2t−z), and call z<t the positive rail. Delete all levels d≤h or d≥t−h; every index there conflicts with its own complement. The remaining levels d are the consecutive integers of parity k strictly between h and t−h (so consecutive levels differ by two); let L be their count. Each has one index on each rail. If a required index is removed, or if two required indices are on opposite rails at levels differing by at most 2h, there is no feasible independent set. Otherwise list the required indices in order of level and let c be the number of sign changes in that list; with zero or one required index c=0. The exact maximum total number of occupied vertices is
```
2 (L − h c).
```

**Proof.** The actual cross distance from i to the reflection of j is the distance represented by (signed d_i + signed d_j)/2 on C_t. On the same rail the midpoint magnitude is strictly between h and t−h, so there is no conflict. On opposite rails the distance is |d_i−d_j|/2, so opposite choices must be separated by at least h blank levels. At most one choice per level is permitted. Each consecutive pair of required indices with a change of rail forces an interval of h blanks between them, and those requirements are disjoint. Conversely, in every such gap choose any h consecutive blanks, fill to the left in the left rail and to the right in the right rail. Where consecutive anchors agree fill the interval with that rail; extend the outer anchors to the two ends. For no anchors use one rail throughout. Every transition has its required blanks and no further conflicts occur. Reflection doubles the number of choices. In the hard prime class p≡1 mod 4, the swapping arithmetic case can occur only for even t and even k: a fixed coset represented by c₀ satisfies x/c₀²=−p^k mod m, m=4x−p≡3 mod 4, while x≡p/4. Applying the Jacobi character to this identity forces (p/m)=−1 and k even, and therefore t even. At h=1 the unanchored capacity there is t−2 and each switch subtracts two.

## Exact arithmetic rows

Use the [two-move divisor-edge model](https://github.com/eliottcassidy2000/math/commit/6284b3363e86c28df8ebc5855b882a4ea58146a1) with edges for −1 and −p. At p=2741 and x=704, the residual is 75 and the coset of 1 has t=10, k=8, with a sheet swap. The actual divisor cloud occupies eight residues of that coset, equal to the unanchored bound. Taking the first three divisors and their complements requires indices 0 and 5 on sheet zero. Their levels are 8 and 2 on opposite rails, forcing one blank and dropping capacity to six. In this case the edge found can be the −p type; d=11 dividing x² gives the checked identity
```
4/2741 = 1/704 + 1/25729 + 1/4513484096.
```
At p=18917, x=4760, m=123, the same t,k and anchors give capacity six against eight. A divisor witness d=160 gives
```
4/18917 = 1/4760 + 1/756680 + 1/22511230.
```
Both identities follow by exact cross multiplication. They illustrate anchoring rather than universal row coverage.

**Finite replay.** The code compares the closed formula to exhaustive mask optimization on 82,144 anchored cycle configurations. The accompanying short-prime-window scan takes p≡1 mod 4 up to 20,000 and m<400; its 5,105 swapped-coset visits yield two strict example rows under the stated first-six-divisors policy (not a global census).

```js
const mod=(v,t)=>(v%t+t)%t, dist=(i,j,t)=>Math.min(mod(i-j,t),mod(j-i,t));
function info(i,t,k){const x=mod(2*i-k,2*t);return [Math.min(x,2*t-x),x<t?0:1];}
function cap(t,k,h,A){
 const levels=Array.from({length:t+1},(_,d)=>d).filter(d=>d>h&&d<t-h&&d%2===k%2);
 const a=A.map(i=>info(i,t,k)).sort((x,y)=>x[0]-y[0]);
 if(a.some(([d])=>!levels.includes(d)))return -1;
 let changes=0;
 for(let j=1;j<a.length;j++)if(a[j][1]!==a[j-1][1]){
  if(a[j][0]-a[j-1][0]<=2*h)return -1;
  changes++;
 }
 return 2*(levels.length-h*changes);
}

let checked=0;
for(let t=2;t<=10;t++)for(let k=0;k<t;k++)for(let h=1;h<=Math.floor(t/2);h++){
 const N=1<<t, closed=Array(N).fill(-1);
 for(let b=0;b<N;b++){
  const A=Array.from({length:t},(_,i)=>i).filter(i=>b>>i&1);
  if(A.every(i=>A.every(j=>dist(i,k-j,t)>h)))closed[b]=2*A.length;
 }
 for(let i=0;i<t;i++)for(let b=0;b<N;b++)if(!(b>>i&1))closed[b]=Math.max(closed[b],closed[b|(1<<i)]);
 for(let b=0;b<N;b++){
  const A=Array.from({length:t},(_,i)=>i).filter(i=>b>>i&1);
  if(cap(t,k,h,A)!==closed[b])throw Error([t,k,h,A,closed[b]]);
  checked++;
 }
}
console.log(checked);
const divs=x=>{const A=[];for(let d=1;d*d<=x;d++)if(x%d===0){A.push(d);if(d*d<x)A.push(x/d)}return A.sort((a,b)=>a-b)};
let count=0,wins=0,ex=[];
for(let p=29;p<=20000;p+=4)if(divs(p).length===2)
 for(let m=3;m<400&&m<=2*p;m+=4){
 const x=(p+m)/4,L=[];for(let z=1;;){L.push(z);z=z*p%m;if(z===1)break;}
 if(L.includes(m-1)||L.length%2)continue;
 const ds=divs(x), D=new Set(ds.map(d=>d%m)), seen=new Set();let hit=null;
 for(const c of D)if(!seen.has(c)){
  const C=L.map(z=>z*c%m), E=C.map(z=>m-z);[...C,...E].forEach(z=>seen.add(z));
  const k=E.findIndex(z=>z*c%m===x%m);if(k<0)continue;
  count++; const used=[...C,...E].filter(z=>D.has(z)).length;
  if(used>cap(L.length,k,1,[]))continue;
  for(let j=1;j<=6&&j<ds.length;j++){
   const S=new Set(ds.slice(0,j).flatMap(d=>[d%m,x/d%m]));
   const a=C.flatMap((z,i)=>S.has(z)?[i]:[]);
   const bound=cap(L.length,k,1,a);
   if(bound<0)break;
   if(used>bound){hit={p,x,m,t:L.length,k,used,j,bound,a,ds,C};break;}
  }
 }
 if(hit){wins++;if(ex.length<3)ex.push(hit);}
}
console.log({count,wins,ex});
```
