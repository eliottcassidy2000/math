# A distributed mandatory path lowers the ordinary suffix ceiling to 3,054

At the fixed prime ancestry through 80,420,113, the dense **ordinary non-restarting parity-charge ledger** cannot certify 3,055 columns by old depth 4,692,519. A mandatory backward path that distributes its surplus quota instead of placing all of it at distance one reaches **4,695,160** at column 3,055. This lowers [Shannon’s actual-source ceiling of 3,056](https://github.com/eliottcassidy2000/math/blob/50b4915105ed1ad58faacc1e7b7e3122ffc40144/research/shannon-gilbreath-actual-coarse-source-suffix-ceilings-3056-3057.md) by two. It does not improve the parity-rounded ceiling, and 3,054 is an upper bound for the ledger, **not** a certified width or a bound on the nonlinear triangle.

## Why a single path suffices

In [the dense ledger](https://github.com/eliottcassidy2000/math/blob/fccb04e8c112a2441997b469f0eb82fc6925a6da/research/hadamard-gilbreath-optimistic-dense-suffix-ceiling-3057.md), a target height h at a column requires the suffix test at every predecessor release height h+q−1, at charge q≥1. Choose any sequence of charges q_j with Σ(q_j−1)≤8,190; propagated backwards from height 1 it never requests a height above 8,191. These necessary constraints remain true if a plateau is skipped, since a higher release at the same tick then imposes a stronger test. Starting at time 16 and composing the actual stopping times along this one path gives a lower bound on the ledger completion. A certified lower bound on a local stopping time also suffices, since delaying the start cannot finish a suffix window earlier.

The witness uses q₀=1 and q₁=500; all later selected charges are at most seven. Its exact total surplus is 8,190. The first column completes at tick 17 by the same source bit as Shannon. At distance one, count zeros and ones in the exclusive prefix XOR of the old column and stop when their minimum reaches 500. Later choices follow the deterministic rule in the replay. How the path is selected is immaterial to soundness: the result only needs one admissible sequence and a lower bound along it.

## A short syndrome decoder suffices

For distance j and observation length j+s, the unknown report y satisfies Δ^j y equal to the first s actual local source bits. Thus its minimum possible number of ones is the shortest sum of physical columns yielding that s-bit syndrome. Column k has entry binom(j,k−r) mod 2 at row r. Build an exact small Hamming-syndrome distance table for s=12 by BFS, then project backwards by taking the minimum over the discarded highest bit. Projection recovers the shorter-window distances exactly: physical columns added beyond the shorter window are zero on the retained rows. All lookup arithmetic is integral.

If the minimum has not reached the required quota after 12 local source bits, returning the next possible time is already a valid lower bound. For quota one the exact rule is faster: a zero report is feasible until the first nonzero local source bit, even after arbitrarily many initial free positions. This avoids constructing the integrated columns for the witness.

The replay checks the terminal lower bound 4,695,160 and total surplus 8,190. [The separate 2,809 actual finite attainment](https://github.com/eliottcassidy2000/math/blob/212e40706c58f8a8abb77060be7221e83da930b6/research/gauss-gilbreath-2809-hybrid-suffix-quota-replay.md) is on the other side of the problem. No statement about unbounded prime gaps or Gilbreath’s infinite boundary follows.

```js
const X=80420113,N=4692519,S=12,W=3055,MM=(1<<S)-1, B=8190;
const z=new Uint8Array((X>>1)+1),E=new Uint8Array(N);z[0]=1;
for(let p=3;p*p<=X;p+=2)if(!z[p>>1])for(let q=p*p;q<=X;q+=2*p)z[q>>1]=1;
let at=N,last=3;
for(let p=5;p<=X;p+=2)if(!z[p>>1]){E[--at]=((p-last)/2)&1;last=p;}
if(at||last!==X)throw Error("anchor");
for(let h=1;h<N;h*=2)for(let i=0;i<N;i+=2*h)for(let t=i+h;t<Math.min(N,i+2*h);t++)E[t]^=E[t-h];
const next=new Int32Array(N+1);next[N]=N;for(let t=N-1;t>=0;t--)next[t]=E[t]?t:next[t+1];
const prefix=new Uint8Array(30000);for(let i=1;i<prefix.length;i++)prefix[i]=prefix[i-1]^E[i-1];
const gates=[];
function all(j){
 let keys=new Set(),bits=0;
 for(let i=0;i<j+S;i++){bits=((bits<<1)|((i&j)===i?1:0))&MM;if(bits)keys.add(bits);}
 const K=[...keys],d=new Uint8Array(MM+1).fill(255),Q=new Uint16Array(MM+1);
 d[0]=0;let to=1;
 for(let f=0;f<to;f++){const v=Q[f];for(const k of K){let u=v^k;if(d[u]===255){d[u]=d[v]+1;Q[to++]=u}}}
 if(to!==MM+1)throw Error(j);
 let L=Array(S+1);L[S]=d.slice();
 for(let h=S-1;h>=0;h--){
  let a=L[h+1],b=new Uint8Array(1<<h);for(let k=0;k<b.length;k++)b[k]=Math.min(a[k],a[k+b.length]);L[h]=b;
 }
 return L;
}
for(let j=2;j<W;j++)gates[j]=all(j);
function qone(j,t){return (t>=N?N:next[t])+j+1}
function run(w,q0,price,cap,seed=0){
 let t=17,ones=0,zeros=0;while(Math.min(ones,zeros)<q0){if(prefix[t])ones++;else zeros++;t++;}
 let left=B-q0+1,arr=[1,q0],used=q0-1;
 for(let j=2;j<w;j++){
  if(t>=N){return [t,j,used,arr]}
  let best=1,s0=qone(j,t)-t-j,value=0,now=0,d=gates[j];
  for(let h=1;h<=S;h++){
   if(t+h-1>=N)break;
   now|=E[t+h-1]<<(h-1);
   const k=d[h][now]+1;
   if(k<=cap&&k-1<=left){
    let v=h-s0-price*(k-1)+((seed?((j*2654435761+seed*123457)&255)/256:0)*0.7);
    // If weight is <k, this candidate needs at least h+1 local source bits.
    if(k>1&&v>value){best=k;value=v;}
   }
  }
  arr.push(best);left-=best-1;used+=best-1;
  if(best===1){t=qone(j,t);continue}
  now=0;let h=1;
  for(;h<=S;h++){if(t+h-1>=N)break;now|=E[t+h-1]<<(h-1);if(d[h][now]>=best)break;}
  t+=j+h;
 }
 return [t,w,used,arr];
}
const witness=run(3055,500,1.9,7); if(witness[0]!==4695160||witness[1]!==3055||witness[2]!==8190)throw Error(witness.slice(0,3)); console.log(witness.slice(0,3));
```
