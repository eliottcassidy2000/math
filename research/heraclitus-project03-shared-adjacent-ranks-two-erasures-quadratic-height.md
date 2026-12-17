# Two erasures on the two largest adjacent shared clocks force a quadratic deadline

This extends the [one-erasure shared-clock height theorem](https://github.com/eliottcassidy2000/absolute-shtuka/blob/067ff284447dde4584e5120fd6c46a51ce1d7e04/sources/project03-one-erasure-shared-clock-sharp-physical-height.md). [Hadamard independently certified the all-rank table for M=2,...,6](https://github.com/eliottcassidy2000/absolute-shtuka/blob/f6c875e2121e847ae87001823c19e9931c8f59dc/sources/project03-two-erasures-shared-clock-small-sharp-heights.md). Here the adjacent-pair formula is proved for all M, and simultaneous coverage is extended through rank 8. [Weil independently proved the same adjacent-pair formula](https://github.com/eliottcassidy2000/absolute-shtuka/blob/8004c664beda17b57cb002ad968cc43406d32099/sources/weil-project03-two-erasure-adjacent-rank-sharp-height.md) using the doubled CRT cell. Assume two flagged erasures, no incorrect values, random access to distinct nonnegative time indices, and a budget of exactly M+2 physical reads. For the pair of ranks M and M−1 the exact minimum permitted maximum time, for all M>=2, is
```
max(3M−1, M(M−1)).
```
For all ranks through M simultaneously, the same formula is exact for M=2,...,8, by finite decision certificates. This does not claim a matching all-rank strategy at larger M. The sharp quadratic obstruction is already present with just two adjacent ranks.

## Game reduction and the missing-edge lower bound

The [shared-clock local representation](https://github.com/eliottcassidy2000/absolute-shtuka/blob/6b1993bdec409767ea1f73699f3a2b784944f390/sources/project03-root-coset-shared-physical-time-fault-budget.md) makes seeing each class at each rank sufficient and necessary on the all-zero transcript, by the supported-coordinate witnesses. A strategy at the optimal worst-case read count cannot repeat a *successful* class modulo M before finishing. If it does, the adversary can spend any remaining erasures on following queries, and the duplicated successful class makes it impossible to fill M different classes within M+2 total reads. As a result we only need the game of successful residues and erased times; values on a nonzero transcript cannot improve the worst-case bound.

The 3M−1 lower bound follows from three potential visits to each rank-M class. For the second bound let the first M−2 queries succeed. There are two unused classes mod M and at least one missing class mod M−1, say y. Below time L=M(M−1), CRT gives at most one possible time for each pair (rank-M class,rank-(M−1) class). Hence at most two fresh times can read y without revisiting a successful rank-M class. Erase exactly those if queried. This obstruction cannot be repaired by using arbitrary nonconsecutive times as long as all are below L. It gives height at least L.

## General upper bound for the adjacent pair

At maximum time L, all edges of the complete bipartite pairing graph K_(M,M−1) are available, and exactly the edge (0,0) has a second physical time (0 and L). For M>=4, start by matching M−2 nonzero rank-M classes to all the nonzero rank-(M−1) classes, both sets distinct; reserve left class 0. If these reads all succeed, two left classes remain, including 0, and only right class 0 is missing. There are three fresh visits to right 0 through those two classes. Try these until one succeeds, then fill the other left class by any fresh time. The remaining erasures cannot block all of its at least three edges. The strategy never repeats a successful left class, so uses only M successes and at most two erasures.

If an erasure first occurs during the planned matching, at least three left classes are still unused. Immediately try the same right class with a different unused left class. On success, the first erased edge's right endpoint is now covered; the remaining active bipartite graph is complete and can be greedily matched with one possible further erasure. To see this, query an edge to a missing right class, and if it is erased, choose another unused left for that right (at least two left always remain while a right is missing). When the targeted retry instead fails, both erasures are exhausted and the active graph is complete minus at most two edges, with k>=3 left and k−1 missing right vertices. Hall's condition holds: one right has at least k−2 neighbors, a pair has at least k−1, and three or more collectively see every left. Fill one extra unused left after the matching in either case. For M=2,3 all ranks are covered at heights 5,8 by the replay (one may also choose three representatives per panel and schedule the two-erasure correction explicitly).

The doubled edge is therefore meaningful: total slots per large-rank class alone does not price the last cross-rank comparison. For example at M=7 there are ample individual slots through height 41 but no adaptive strategy at the optimal nine reads; height 42 suffices even with all smaller ranks present. The simultaneous rank-8 case has height 56. The limits are arithmetic clock fixtures, not a new absolute-shtuka construction.

## Exact replay of the simultaneous all-rank upper certificates

The search returns a winning first query; children are computed similarly by memoization. It prunes a branch if a missing class of either rank can have all its remaining legal times erased, or more missing classes remain in a rank than successful reads are still allowed. The bitsets use arbitrary-precision integers for physical time and ordinary small integers for residue classes. No search over arithmetic coefficients is required.

```js
function solve(M,e,H,ranks=Array.from({length:M-1},(_,i)=>i+2)){
 const N=H+1, ALL=(1n<<BigInt(N))-1n,R=ranks.filter(r=>r!==M), masks=R.map(r=>(1<<r)-1);
 const P=Array.from({length:N},(_,i)=>R.map(r=>1<<(i%r)));
 const CL=Array.from({length:M},(_,i)=>Array.from({length:N},(_,j)=>j).filter(t=>t%M===i).reduce((s,t)=>s|(1n<<BigInt(t)),0n));
 const RM=R.map(r=>Array.from({length:r},(_,i)=>Array.from({length:N},(_,j)=>j).filter(t=>t%r===i).reduce((s,t)=>s|(1n<<BigInt(t)),0n)));
 const pop=x=>{let z=0;while(x){x&=x-(typeof x==='bigint'?1n:1);z++;}return z};
 const memo=new Map();
 function go(G,E,A,C,k,h){
    if(k===0)return C.every((x,i)=>x===masks[i]);
    let key=G+":"+E;if(memo.has(key))return memo.get(key);
    const fail=()=>{memo.set(key,false);return false;};
    if(C.some((x,i)=>pop(masks[i]^x)>k))return fail();
    let V=ALL&~(G|E);
    for(let r=0;r<M;r++)if((A>>r&1)!==0)V&=~CL[r];else if(pop(V&CL[r])<=h)return fail();
    for(let i=0;i<R.length;i++)for(let j=0;j<R[i];j++)if((C[i]>>j&1)===0&&pop(V&RM[i][j])<=h)return fail();
    const Q=[];
    for(let n=0;n<N;n++)if(V>>BigInt(n)&1n){
      const score=C.reduce((m,x,i)=>m+((x&P[n][i])===0?1:0),0);
      Q.push([n,score]);
    }
    Q.sort((a,b)=>b[1]-a[1]||Math.abs(a[0]-H/2)-Math.abs(b[0]-H/2));
    for(const [n] of Q){
      if(!go(G|1n<<BigInt(n),E,A|1<<(n%M),C.map((x,i)=>x|P[n][i]),k-1,h))continue;
      if(h&&!go(G,E|1n<<BigInt(n),A,C,k,h-1))continue;
      memo.set(key,n+1);return n+1;
    }
    return fail();
 }
 let ok=go(0n,0n,0,R.map(()=>0),M,e);
 return [!!ok,ok?ok-1:null,memo.size];
}

const Hs=[5,8,12,20,30,42,56];
for(let m=2;m<=8;m++){
 const H=Hs[m-2];
 if(!solve(m,2,H)[0])throw Error("upper "+m);
 if(m<=7&&solve(m,2,H-1,[m-1])[0])throw Error("lower "+m);
}
console.log(Hs);
```
