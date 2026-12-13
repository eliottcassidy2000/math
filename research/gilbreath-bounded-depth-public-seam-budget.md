# Exact public-seam budget on bounded-depth Gilbreath strips

The [private-pin atlas and its cross-owner obstruction](https://github.com/eliottcassidy2000/math/commit/55605fa26c552026c9c81df09d5bd9f9d056d39f) give a finite menu of exact-read sets for each cone after its public residue and cap information is known. A pin may be shared for free between cones of the same chosen winner-owner, but across different owners it must be promoted to a public seam bit. Buy an exact value once, not once per cone. For residue mod six and cap at most seven, every ambiguous top value is 1 versus 7, so this sale really costs one bit.

## Exact transfer

Process cones in increasing order of their left top index. The state for each top index still within reach of a forthcoming cone is one of: untouched, first-used by a particular owner, or already public. For each valid menu choice, an untouched pin records the owner, a repeated same-owner or public pin costs zero, and a new use by a different owner changes the state to public and adds its price. Once all cones with left index i have been processed, forget the state of site i: it cannot recur. Keep the least cost for each active state. If two histories agree on this state, every future menu choice incurs the same additional costs, so the Bellman recursion is exact.

Equivalently, minimize over a menu choice for each cone, paying the site weight exactly when two distinct owners select it. To see equality with the promoted-bit model, a certificate using some shared public information can be completed by counting those public sites among its chosen pins. Conversely every collection of menu choices can be realized by publishing exactly its multiply owned bits. Sites bought but used by no certificate, or used by only one owner, can be dropped. This also shows why retaining only the union of used sites is insufficient: it forgets first ownership.

For depth bounded by D, the active register has at most D+1 sites. With larger-parent owners every owner lies in its own top interval, so at an active site the possible previous owners lie within D of it. Thus the state count is at most (2D+3)^(D+1), and the sweep is linear in strip length at fixed D once the menus are provided. Arbitrary budget-respecting infinite choices exist iff the corresponding finite subfamilies all admit choices meeting the same finite budget, by the finitely branching compactness argument. The finite amplification here shows why any global claim needs a budget rather than no sharing at all.

## Actual consecutive primes, depth exactly two

Use the first N half-gaps starting at 3 to 5. Retain orange depth-two cells with individual top cap <=7. Announce the local cap and the mod-six residues, test all prime-offset wheels (only 2 and 3 matter for four points), and compare a separate owner per cone with the actual larger-parent source as owner. Exact results:
```
 N       orange cones tested   distinct cone owners   larger-parent owners
 64              21                    2                      1
 256             80                    8                      4
 512            144                   12                      6
 1024           266                   23                     13
 2048           485                   29                     15
 4096           879                   39                     20
 8192          1647                   73                     36
```
The last two columns are minimal numbers of promoted bits, not numbers of owners or upper bounds on orange height. In particular winner sharing nearly halves the observed price at N=8192 but does not eliminate it. The increasing values are finite checks, not a proof that the infinite budget diverges.

## An explicit infinite obstruction conditional on prime tuples

The cross-owner motif has consecutive raw prime offsets (0,2,12,26,30,32). This six-set is admissible: modulo 2, 3 and 5 it misses a residue, and every larger prime exceeds its cardinality. For each skipped offset between 0 and 32, choose a different auxiliary prime greater than 32, and impose that it divides the translated skipped label. CRT combines these congruences; none of their primes can divide a prescribed label because all offset differences have magnitude less than the auxiliary prime. The resulting six linear forms are still admissible at every prime. Dickson's conjecture would make them simultaneously prime at infinitely many starts, and the auxiliary primes make all skipped labels composite once the start is large enough. Thus the *consecutive* motif would occur infinitely often. Disjoint occurrences force distinct common seam bits, so no finite global budget can work in this read model, even at depth exactly two. This conditional divergence is consistent with an orange-free outer wedge: these depth-two cells lie ever farther inside it. The finite lower bounds and algorithm do not assume Dickson.

## Replay
```js
const N=8192,B=110000,ps=[],F=new Uint8Array(B+1);
for(let i=2;i<=B;i++)if(!F[i]){
  ps.push(i);if(i*i<=B)for(let j=i*i;j<=B;j+=i)F[j]=1;
}
const g=ps.slice(1,N+1).map((p,i)=>(ps[i+2]-p)/2);
const fold=a=>Math.abs(Math.abs(a[0]-a[1])-Math.abs(a[1]-a[2]));
function menu(a){
  const cap=Math.max(...a),bad=[];
  for(let m=0;m<8;m++){
    const w=a.map((x,j)=>m>>j&1?8-x:x);
    if(w.some((x,j)=>x<1||x>cap||x%6!==a[j]%6)||fold(w)>1)continue;
    let z=0;const o=[0,...w.map(x=>z+=2*x)];
    if(new Set(o.map(x=>x%3)).size!==3)bad.push(m);
  }
  const M=[];
  for(let m=0;m<8;m++)if(bad.every(x=>x&m)&&M.every(x=>(x&m)!==x))M.push(m);
  return M;
}
function solve(n,merge){
  let S=new Map([["-2,-2",0]]);
  for(let i=0;i<n-2;i++){
    const a=g.slice(i,i+3);
    const M=fold(a)>=2&&Math.max(...a)<=7?menu(a):[0];
    const L=Math.abs(a[0]-a[1]),R=Math.abs(a[1]-a[2]);
    const owner=!merge?i:L>=R?(a[0]>=a[1]?i:i+1):(a[1]>=a[2]?i+1:i+2);
    const S2=new Map;
    for(const [key,price] of S){
      const s=key.split(",").map(Number);s.push(-2);
      for(const m of M){
        const t=s.slice();let c=price;
        for(let j=0;j<3;j++)if(m>>j&1){
          if(t[j]===-2)t[j]=owner;
          else if(t[j]!==-1&&t[j]!==owner){t[j]=-1;c++;}
        }
        const k=t.slice(1).join(",");
        S2.set(k,Math.min(c,S2.get(k)??Infinity));
      }
    }
    S=S2;
  }
  return Math.min(...S.values());
}
const ns=[64,256,512,1024,2048,4096,8192];
if(ns.map(n=>solve(n,false)).join()!=="2,8,12,23,29,39,73")throw Error("cone price");
if(ns.map(n=>solve(n,true)).join()!=="1,4,6,13,15,20,36")throw Error("owner price");
```
