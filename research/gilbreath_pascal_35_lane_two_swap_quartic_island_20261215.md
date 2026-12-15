# A two-swap island of optimal 35-lane Pascal certificates

**Finite exact on the prime 84,047 calibration, within the 128 raw addresses containing S=40.** In the graph of saturated 35-lane banks, start at [Hadamard's bank](gilbreath_pascal_35_lane_information_optimum_20261214.md); an edge replaces one or two lanes, preserving the 35-driver guarantee with 35 queries. Its connected component has exactly **18 banks**. All retain the same 16-address face flagged by [the quartic lane test](gilbreath_35_lanes_fermat_cubic_face_and_odd_cycle_20261215.md). Thus cubic interpolation cannot be restored by any sequence of one- or two-lane replacements within this plane. This says nothing about other components, larger jumps, different planes, or the Gilbreath wall.

## The exact move test

Inherit [the meet-closure and parity criterion](gilbreath_pascal_saturated_lane_certificates_erasures_and_nested_orders_20261214.md). A bank A is saturated iff it is closed under bitwise AND and b(q)=|{r∈A:r⊆q}| mod 2 for each q∈A. For a replacement D→E of equal sizes, let s_A(v) be the binary signature on the *old* bank: its q-coordinate is 1 when v⊆q. The old survivors A\D keep their labels, so necessarily

    XOR{s_A(d):d∈D} = XOR{s_A(e):e∈E} on A\D.

Conversely this equality, closure of the new set and the parity tests at the newly added lanes are sufficient. The replay checks all parities as well. For a two-swap, hash every unordered outside pair by the XOR of its signatures; for each removed pair inspect the four buckets obtained by varying the two removed coordinates. This compares actual shared addresses, not merely their number. It is the same style of marked exchange as the [archived slide register](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/tiling-slides-golden-memory-square-sum-graceful-registers.md), but the invariants here are meet closure and the literal prime-label bits.

## The component and its common quartic mark

The one-swap component is the Cartesian product of K₃ on choices {43,59,187} and a six-vertex graph. In the order

    (296,312,313) (296,297,312) (296,297,360)
    (296,297,440) (296,440,441) (424,440,441)

the second graph has edges 12, 23, 24, 34, 45, 56. All banks have the same other 31 lanes. There are 36 one-swap edges. The two-swap check finds 108 directed valid two-swap moves, all within the component. A sequence of any length therefore cannot leave those 18 states.

The shared four-face is {248,…,255,504,…,511} with axes 1,2,4,256. Every cubic has even total XOR on the face. There is also an exact explanation of the observed odd XOR independent of row reduction: substitute the inherited saturation parity formula at every face vertex and interchange the sums. A selected lane r contributes mod 2 precisely when it is below the face top and contains all four varying axes. Only r=511 does so in each of the 18 banks.

Next structural target: test whether moves on three or more lanes connect to another optimal component, or find a separating invariant not confined to this local graph. The separate [sparse wheel-splice construction](gilbreath_sparse_wheel_splices_capped_gap_barrier_20261215.md) warns against promoting any such local address statement to arithmetic control of prime-gap windows.

## Replay (Node JavaScript)

```js
const Q=[40,56,104,120,168,184,248,41,57,185,249,42,58,106,122,170,186,250,187,251,252,253,254,255,296,312,504,313,505,506,507,508,509,510,511].sort((a,b)=>a-b);
const D=Array.from({length:512},(_,x)=>x).filter(x=>(x&40)===40);
const sub=(a,b)=>(a&b)===a,p=[],sieve=new Uint8Array(110000);
for(let x=2;p.length<8195;x++)if(!sieve[x]){p.push(x);for(let j=x*x;j<sieve.length;j+=x)sieve[j]=1;}
if(p[8192]!==84047)throw Error("prime fixture");
const b=Array.from({length:512},(_,x)=>{let v=0;for(let j=0;j<16;j++)v^=((p[8192-512*j-x]-1)>>1)&1;return v;});
function sat(A){const S=new Set(A);for(const x of A){if((A.filter(y=>sub(y,x)).length&1)!==b[x])return false;for(const y of A)if(!S.has(x&y))return false;}return true;}
const key=a=>a.join(), banks=[Q],seen=new Set([key(Q)]);let one=0,tries=0,two=0,hashed=0;
for(const A of banks){const S=new Set(A);
for(const r of A)for(const s of D)if(!S.has(s)){tries++;
 const T=[...A.filter(x=>x!==r),s].sort((a,b)=>a-b);if(sat(T)){one++;const k=key(T);if(!seen.has(k)){seen.add(k);banks.push(T);}}
}}
const common=[40,41,42,56,57,58,104,106,120,122,168,170,184,185,186,248,249,250,251,252,253,254,255,504,505,506,507,508,509,510,511];
const triples=[[296,312,313],[296,297,312],[296,297,360],[296,297,440],[296,440,441],[424,440,441]];
for(const a of [43,59,187])for(const h of triples)if(!seen.has(key([...common,a,...h].sort((a,b)=>a-b))))throw Error("component roster");
for(const A of banks){
 const S=new Set(A),rest=D.filter(x=>!S.has(x)),P=new Map(),sig=x=>A.reduce((v,q,i)=>sub(x,q)?v|(1n<<BigInt(i)):v,0n),m=rest.map(sig);
 if(A.filter(r=>sub(263,r)).join()!=="511")throw Error("quartic witness");
 for(let i=0;i<rest.length;i++)for(let j=i+1;j<rest.length;j++){const k=m[i]^m[j];if(!P.has(k))P.set(k,[]);P.get(k).push([rest[i],rest[j]]);}
 for(let i=0;i<35;i++)for(let j=i+1;j<35;j++){const u=1n<<BigInt(i),v=1n<<BigInt(j),q=(sig(A[i])^sig(A[j]))&~(u|v);
 for(const k of [q,q|u,q|v,q|u|v])for(const pair of P.get(k)??[]){hashed++;
  const T=[...A.filter((_,k)=>k!==i&&k!==j),...pair].sort((a,b)=>a-b);if(!sat(T))continue;two++;if(!seen.has(key(T)))throw Error("two-swap escape");
 }}
}
if([banks.length,one,tries,two,hashed].join()!=="18,72,58590,108,276928")throw Error("counts");
```
