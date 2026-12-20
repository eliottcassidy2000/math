# Fan-in eight is necessary for twelve fresh reads with one fixed spare toggle

[Euler's footprint census](https://github.com/eliottcassidy2000/math/blob/acabd2fee779955bdf07c56b51c887c8cfd247f8/research/euler-three-lie-tree-raw-pascal-footprint.md) gives fan-in eight for the published [twelve-attempt, three-lie policy](https://github.com/eliottcassidy2000/math/blob/04562943694afab7a5699ec59f33764db9d6c5de/research/shannon-gilbreath-pascal-three-lies-one-spare-twelve-sharp.md) at several choices of spare. Here **eight is sharp among all adaptive twelve-query trees using the four marked toggles and one fixed spare toggle**, not just the published tree. Some branch must query the terminal toggle 12 alone as a toggle-coordinate functional. In the original clock that functional pools eight raw sites. This is not a lower bound on strategies that use multiple outside toggles.

The simplification is to test the most permissive projected family with just that one functional omitted. Write toggle masks in local order 2,3,4,12,spare. The omitted functional is mask 8. For spare toggle 9 and raw fan-in six, the available masks are **exactly the other thirty nonzero masks**: XOR of the Pascal submask ideals is the correct raw lift. For *any* spare, fan-in at most seven always omits mask 8, possibly along with other masks. Thus ruling out twelve attempts in the larger thirty-mask projected family proves the requested sharp lower bound uniformly over spares. Conversely the published tree uses fan-in at most eight with spare 1 and realizes the sharp twelve-attempt total.

## Exact decision replay

The reference has local marked weight four and no spare on. Every local weight-at-most-three word is realizable by setting all other toggles to zero, so a policy on these five coordinates must handle this exact projected family, not a relaxation of its raw input. Maintain sets of words spending each of zero through three lies, the reference lie count, and the list of used masks. A state ends when one side is impossible; otherwise both replies to an unused mask must work. A live rival whose remaining lie budget plus the reference's is at least the remaining query budget cannot be separated. A query that leaves the entire state unchanged on an agreement may be dropped: following that agreement costs neither side anything, frees its mask, and works with one fewer query. The remaining ordering is a search order only.

The replay uses the source recurrence, but enumerates every allowed opening mask because deleting the terminal functional breaks permutation symmetry on the four marks. It rules out the thirty-mask family in 8,951,278 calls (1,443,676 memo entries); there is no reliance on one fixed opening, on independent errors, or on a transposed clock.

```js
const notify=()=>{};
function solvePhysical(o,F,t,depth){
const N=32,ref=15,par=new Uint8Array(N),pop=new Uint8Array(N),bad=[];for(let x=1;x<N;x++){pop[x]=pop[x>>1]+(x&1);par[x]=pop[x]&1}for(let x=1;x<N;x++)if(pop[x^ref]<=3)bad.push(x);
const S=[2,3,4,12,o];function lift(q){let a=0;for(let i=0;i<5;i++)if(q>>i&1)for(let j=S[i]-1;;j=(j-1)&(S[i]-1)){a^=1<<j;if(!j)break;}return a;}const wt=x=>x?1+wt(x&(x-1)):0;let qs=Array.from({length:N-1},(_,i)=>i+1).filter(q=>wt(lift(q))<=F), qm=qs.map(q=>1n<<BigInt(q));let W=(1n<<BigInt(bad.length))-1n,mask=qs.map(q=>bad.reduce((r,x,i)=>par[q&x]?r|1n<<BigInt(i):r,0n));let memo=new Map(),nodes=new Map(),calls=0;
function rec(A,r,d,used){
calls++;if(r>t||A.every(x=>!x))return true;if(!d)return false;let lowest=A.findIndex(x=>x);if(2*t-r-lowest+1>d)return false;
let K=r+":"+d+":"+used+":"+A.join(",");if(memo.has(K))return memo.get(K);
let C=[];for(let i=0;i<qs.length;i++)if(!(used&qm[i])){let m=mask[i],z=W^m;let a=A.map((x,j)=>(x&z)|(j?A[j-1]&m:0n)),b=A.map((x,j)=>(x&m)|(j?A[j-1]&z:0n));
let la=a.findIndex(x=>x),lb=b.findIndex(x=>x);if(la>=0&&2*t-r-la+1>d-1||r<t&&lb>=0&&2*t-r-lb>d-1)continue;
let aw=a.reduce((x,y)=>x|y,0n),bw=b.reduce((x,y)=>x|y,0n);if(a.every((x,j)=>x===A[j]))continue;let weight=x=>{let n=0;while(x){x&=x-1n;n++}return n};C.push([Math.max(weight(aw),r<t?weight(bw):0),weight(aw)+(r<t?weight(bw):0),i,a,b])}
C.sort((a,b)=>a[0]-b[0]||a[1]-b[1]||a[2]-b[2]);for(let [_,__,i,a,b] of C){let u=used|qm[i];if(rec(a,r,d-1,u)&&rec(b,r+1,d-1,u)){memo.set(K,true);nodes.set(K,qs[i]);return true}}memo.set(K,false);return false
}
let A=[W,...Array(t).fill(0n)],tested=[];
for(let i=0;i<qs.length;i++){let q=qs[i],m=mask[i],z=W^m,L=[z,m,...Array(t-1).fill(0n)],R=[m,z,...Array(t-1).fill(0n)];let ok=rec(L,0,depth-1,qm[i])&&rec(R,1,depth-1,qm[i]);tested.push([q,ok,calls,memo.size]);notify([o,t,q,ok,calls,memo.size]);if(ok){let expand=(A,r,d,used)=>{if(r>t||A.every(x=>!x))return null;let K=r+":"+d+":"+used+":"+A.join(","),q=nodes.get(K),i=qs.indexOf(q),m=mask[i],z=W^m;let a=A.map((x,j)=>(x&z)|(j?A[j-1]&m:0n)),b=A.map((x,j)=>(x&m)|(j?A[j-1]&z:0n));return [q,expand(a,r,d-1,used|qm[i]),expand(b,r+1,d-1,used|qm[i])]};
return {o,t,depth,tested,tree:[q,expand(L,0,depth-1,qm[i]),expand(R,1,depth-1,qm[i])]} }}
return {o,t,depth,tested,tree:null}
}

const x=solvePhysical(9,6,3,12),last=x.tested.at(-1);
if(x.tree||x.tested.length!==30||last[2]!==8951278||last[3]!==1443676)throw Error(JSON.stringify(x.tested));
```

This addresses the cost of obtaining the finite parity diagnostic. It does not bound raw prime-gap observations or prove the infinite Gilbreath conjecture.
