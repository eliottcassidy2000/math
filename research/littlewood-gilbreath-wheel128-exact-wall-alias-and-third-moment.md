# Exact swap fiber of the cap-30 wheel: 14 hidden bits and a third-moment cutoff

**Finite-exact for the [128-gap wheel tape](littlewood-gilbreath-wheel-single-added-gap-30-not-24.md).** This gives the whole fiber inside its legal adjacent-swap family, strengthening the earlier independent subset and contrasting the [256-gap hidden-seam family](gilbreath-wheel-256-safe-swap-family-and-hidden-seams.md). No actual consecutive-prime realization is asserted.

Normalize raw gaps by six. The 25 legal unequal swaps, in zero-based tail positions, are
`12, 15, 19, 29, 31, 34, 47, 49, 51, 64, 66, 68, 77, 79, 84, 86, 91, 96, 101, 103, 105, 110, 113, 117, 122`.
They are all disjoint. One edit moves exactly its intermediate wheel vertex, so every subset remains legal and there are 2^25 distinct tapes with the same multiset. The exact same-wall fiber is the free cube on just the 14 swaps
`15, 29, 34, 47, 49, 64, 66, 84, 91, 96, 101, 110, 117, 122`.
These exchange normalized 1 with 5 (raw 6 with 30). **Every one of the 16,384 aliases has the same full seam as well as the same wall**. No combination containing a normalized 2↔5 swap has the original wall, even though eight early choices survive the first 34 rows. Across the full 2^25 family there are exactly **2,048 different seam traces**, determined by the eleven 2↔5 choices. This differs from the cap-14 example where the original wall fiber itself contained distinct seams.

## Exact reduction to 32 integer prefixes and 256 binary continuations

A row-34 interior cell has a 35-site circular window. Enumerate only the subsets of swaps whose endpoints meet that window. There are 29,392 local evaluations over all 128 windows, and every result is 0 or 1. Row 33 still has height 2 on some variant, so the common binary cutoff 34 is sharp. Only five swap sites can affect the seam before it joins this binary tail. Their 32 choices all give seam 2 or 4 at depth 34.

From then on the even seam flips between 2 and 4 exactly when the binary interior companion is 1. The contribution of a late edit is therefore linear by Pascal parity. The twelve late parity-neutral swaps cost no reads and can be removed. For each early case, enumerate the eight remaining late swaps on the affine seam word, and require that the affine seam sends every reference wall value to the next one. Only the four early choices ∅, {15}, {29}, {15,29}, with every late parity-changing swap off, pass. Row 128 of the binary interior is zero because the period is 128. We include depth 129 in the match to rule out a terminal seam of 4.

For the seam count, the eleven adjacent toggle vectors at the parity-changing sites have rank 11 after (I+S)^34, by cyclic binary elimination. The full seam recovers the post-cutoff binary taps from its consecutive 2/4 values. The first 128 left taps determine the marked row by the unit-diagonal binomial matrix. Thus distinct parity assignments really require distinct seams.

## A finite moment and admissibility distinction

For a subset J of hidden swaps, the change in the raw gap moment of degree d is `24 sum_(i in J)(i^d−(i+1)^d)`. This turns matching gap moments through degree d into matching moments of the swap addresses through degree d−1. The two choices {34,47} and {15,66} agree on the multiset and on gap moments through degree two: each has size two and address sum 81. Their wall and seam also agree. On this finite cube the third gap moment repairs the ambiguity when combined with degrees one and two: the signatures (cardinality, sum, sum of squares) of the 16,384 address sets are all distinct by integer enumeration. Raw single-cell reads would require exactly 14 positions, since the reference and each of its fourteen singleton edits differ on disjoint two-site supports.

The prime-tuple admissibility cutoff is also exact in this swap family. All original-wall aliases remain admissible through **16 tail gaps** after the initial 4 and fail at gap 17, mod 13. If the wall may change, swapping at position 12 extends the best prefix to **20 tail gaps**, failing at gap 21, also mod 13. This swap is necessary for the improvement. Only 12, 15, 19 can move an endpoint by gap 21, so testing their eight choices suffices. A prime larger than the number of endpoints cannot be the first obstruction.

## Replay core

```js
const w=[..."12122122111225515212521112212152521511211122121151525111212221211515252555515252555515255551555515555152525555155255515555155555"].map(Number),P=128,T=34;
const ok=x=>[5,7,11].every(p=>x%p);let r=23,S=[];
for(let i=0;i<P;i++){
 if(i>0&&i+1<P&&w[i]!==w[i+1]&&ok(r+w[i+1]))S.push(i);
 r+=w[i];
}
if(S.length!==25||S.some((x,i)=>i&&x<S[i-1]+2))throw Error("swaps");
const edit=J=>{const u=w.slice();for(const i of J)[u[i],u[i+1]]=[u[i+1],u[i]];return u;};
const sel=(J,m)=>J.filter((_,i)=>m>>i&1);
function run(h){
 let a=4,x=1,A=[],C=[];
 for(let k=0;k<=P+1;k++){
  A.push(a); C.push(x); x=Math.abs(x-a);
  a=Math.abs(a-6*h[0]);h=h.map((y,i)=>Math.abs(y-h[(i+1)%P]));
 }
 return {A,C};
}
function local(T){
 let tests=0,cap=0;
 for(let s=0;s<P;s++){
  const Q=S.filter(i=>(i-s+P)%P<=T||(i+1-s+P)%P<=T);
  for(let m=0;m<1<<Q.length;m++){
   const u=edit(sel(Q,m)), v=Array.from({length:T+1},(_,i)=>u[(s+i)%P]);
   for(let n=T;n>0;n--)for(let i=0;i<n;i++)v[i]=Math.abs(v[i]-v[i+1]);
   cap=Math.max(cap,v[0]);tests++;
  }
 }
 return [cap,tests].join();
}
if(local(33)!=="2,25456"||local(34)!=="1,29392")throw Error("interior");
const E=S.filter(i=>i<T),L=S.filter(i=>i>=T&&((w[i]^w[i+1])&1));
const q=run(w),delta=L.map(i=>run(edit([i])).A.slice(T).map((a,j)=>+(a!==q.A[T+j])));
const aliases=[],seams=new Set();
for(let m=0;m<1<<E.length;m++){
 const e=sel(E,m),b=run(edit(e));
 if(![2,4].includes(b.A[T]))throw Error("seam cutoff");
 const early=b.C.slice(0,T+1).every((z,i)=>z===q.C[i]);
 for(let n=0;n<1<<L.length;n++){
  const A=b.A.slice(T).map((x,k)=>
    ((x===4?1:0)^delta.reduce((u,c,i)=>u^((n>>i&1)*c[k]),0))?4:2);
  seams.add(b.A.slice(0,T).join()+":"+A.join());
  if(early&&A.slice(0,-1).every((a,j)=>Math.abs(q.C[T+j]-a)===q.C[T+j+1]))aliases.push([...e,...sel(L,n)]);
 }
}
if(JSON.stringify(aliases)!=="[[],[15],[29],[15,29]]"||seams.size!==2048)throw Error("fibers");
const J=S.filter(i=>!((w[i]^w[i+1])&1)), sig=new Set();
for(let m=0;m<1<<J.length;m++){
 const A=sel(J,m),key=[A.length,A.reduce((s,i)=>s+i,0),A.reduce((s,i)=>s+i*i,0)].join();
 if(sig.has(key))throw Error("third moment");sig.add(key);
}
const primes=[3,5,7,11,13,17,19,23]; // no larger modulus can fill by the 21st tail gap
for(let m=0;m<8;m++){
 const B=sel([12,15,19],m),u=edit(B);
 let r=4,L=primes.map(p=>new Set([0,4%p])),hit=-1;
 for(let i=0;i<21;i++){
  r+=6*u[i];let p=primes.findIndex((p,j)=>{L[j].add(r%p);return L[j].size===p;});
  if(p>=0){if(primes[p]!==13)throw Error("blocking prime");hit=i;break;}
 }
 if(hit!==(B.includes(12)?20:16))throw Error("admissibility");
}
```
