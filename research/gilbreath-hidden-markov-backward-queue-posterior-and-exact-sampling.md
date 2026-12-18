# Reverse the hidden-state expiry queue to sample safe walls exactly

[Euler's hidden-state forward queue](https://github.com/eliottcassidy2000/math/blob/bcce542a479aaa704d5b249cfa67d55b964d5e96/research/gilbreath-hidden-markov-last-mark-affine-queue.md) gives the total safe mass even with singular transition matrices. The same marked windows admit a **backward** queue. Together they supply posterior marks and a sequential sampler for the whole safe hidden path, with the same O(Nk³) arithmetic bound rather than a quadratic table of last-mark states.

Write A_i for the matrix appending an inner mark and B_i for an extreme mark, for row-vector weights on k hidden states. Fix the compatible protected starter and label its final mark 0 for the remaining scan. The i-th remaining window needs its last mark at least L_i. As in the [last-mark anchor rule](gilbreath-last-mark-exact-scan-and-linear-markov-safety.md), set R(a) to the first i with L_i>a; use N+1 if absent. It is nondecreasing in a, even when L_i fluctuates, and is computed in one pass using the running maximum of L_i.

## Reverse messages with one moving expiry interval

Let H_a be the column vector of safe continuation weights immediately after a mark at a, conditioned on that site's hidden state. Set H_N=1 (the all-ones column). With I the identity matrix, define affine maps M_i(v)=B_i v+A_i H_i; composition is named in physical site order, so M_i is outermost for the earlier i. Then
```
 H_a = (M_(a+1) ∘ ... ∘ M_e)(w),
 e=min(N,R(a)),   w=1 if R(a)>N, and w=0 otherwise.
```
The products enumerate the next mark time b, preceded by extremes. A mark at b=R(a) is allowed, but one more extreme at that site is forbidden, explaining the zero terminal. If no expiry occurs, a no-further-mark history is allowed, explaining the one terminal. This derives the formula independently of any invertibility.

Compute in decreasing a. Each new map M_(a+1) is now known and enters on the left; the right endpoint e only moves left, dropping expired rightmost entries. Use Euler's associative two-stack queue with the reversed queue order. Each map is inserted and removed at most once. Multiplying affine aggregates uses O(k³) operations. This is O(Nk³) arithmetic in all, O(Nk²) storage, and permits singular or zero transitions.

## What the two messages recover

Let h_i be the forward vector of histories surviving through i with a mark at i, and let Z>0 be the full safe mass. The posterior weight of a mark at i in hidden state j is h_i(j) H_i(j)/Z. No independence of new marks is needed; only the supplied hidden-state matrices are used.

To sample a safe history, first sample the hidden start from weights proportional to initial mass times H_0. During the sample keep the actual last mark a and the remaining map interval through min(R(a),N). To decide site i, remove M_i from the front. Let V be evaluation of the remaining aggregate with terminal one or zero according to the old expiry. Given current state x, sample the next state y and mark from the weights
```
inner:   A_i(x,y) H_i(y)
extreme: B_i(x,y) V(y).
```
Their total is the correct continuation weight at the current state. If an inner mark is drawn, replace a by i and extend the queue on the right to its new expiry; this endpoint never moves left. If an extreme is drawn, keep the old expiry. Thus a second two-stack queue (now normal order) suffices for a complete sampled history, again at O(Nk³) arithmetic cost. Taking conditional ratios proves exact sampling by telescoping; no claim is made about unit cost for rational random bits. When Z=0 there is no conditional law.

## Integer replay

Check all backward entries against direct enumeration for hundreds of short inhomogeneous size-two hidden chains, including zeros, then verify that a branch chosen with positive continuation weight always survives. No genuine prime-height mark law is inferred.

```js
const I=[[1n,0n],[0n,1n]],Z=[0n,0n],one=[1n,1n], add=(a,b)=>a.map((v,i)=>v+b[i]);
const mv=(B,v)=>B.map(r=>r.reduce((s,x,i)=>s+x*v[i],0n));
const mm=(A,B)=>A.map((r,i)=>B[0].map((_,j)=>r.reduce((s,x,k)=>s+x*B[k][j],0n)));
const F=(a,b)=>[mm(a[0],b[0]),add(mv(a[0],b[1]),a[1])];
const ev=(f,v)=>add(mv(f[0],v),f[1]);
function fifo(op){
 const L=[],R=[],id=[I,Z];
 return {put(x){R.push([x,op(R.at(-1)?.[1]??id,x)]);},
 drop(){if(!L.length)while(R.length){const [x]=R.pop();L.push([x,op(x,L.at(-1)?.[1]??id)]);} if(!L.length)throw Error("empty");L.pop();},
 total(){return op(L.at(-1)?.[1]??id,R.at(-1)?.[1]??id);}};
}
function tables(l,A,B){
 const N=l.length-1, R=Array(N+1).fill(N+1),H=[],M=[];let z=0;
 for(let i=1;i<=N;i++)while(z<l[i])R[z++]=i;
 const Q=fifo((a,b)=>F(b,a));let end=N;
 for(let a=N;a>=0;a--){
  if(a<N){
   Q.put(M[a+1]);
   while(end>Math.min(R[a],N)){Q.drop();end--;}
  }
  H[a]=ev(Q.total(),R[a]>N?one:Z);
  if(a)M[a]=[B[a],mv(A[a],H[a])];
 }
 return {H,R,M};
}
function sampler(T,A,B,start){
 const {H,R,M}=T,N=H.length-1;if(!H[0][start])return null;
 const Q=fifo(F);let h=start,a=0,end=0,draw=[];
 for(let r=1;r<=Math.min(R[0],N);r++){Q.put(M[r]);end=r;}
 for(let i=1;i<=N;i++){
  Q.drop();
  const X=ev(Q.total(),R[a]>N?one:Z);
  const candidates=[...X.map((w,j)=>[0,j,w*B[i][h][j]]),...H[i].map((w,j)=>[1,j,w*A[i][h][j]])];
  const [b,j]=candidates.find(x=>x[2]>0n);
  draw.push(b);h=j;if(b){a=i;while(end<Math.min(R[a],N))Q.put(M[++end]);}
 }
 return draw;
}
let seed=51;const rnd=n=>(seed=(Math.imul(seed,1664525)+1013904223)>>>0)%n;
for(let N=1;N<=6;N++)for(let t=0;t<60;t++){
 const K=()=>Array.from({length:N+1},()=>Array.from({length:2},()=>[BigInt(rnd(7)),BigInt(rnd(5))]));
 const l=Array.from({length:N+1},(_,i)=>rnd(i+1)),A=K(),B=K(), T=tables(l,A,B);
 for(let a=0;a<=N;a++)for(let h=0;h<2;h++){
  let w=0n;
  function go(i,h,b,m){
   if(i>N){w+=m;return;}
   for(let j=0;j<2;j++){
    if(b>=l[i])go(i+1,j,b,m*B[i][h][j]);
    go(i+1,j,i,m*A[i][h][j]);
   }
  }
  go(a+1,h,a,1n);if(w!==T.H[a][h])throw Error("backward");
 }
 let a=0,x=sampler(T,A,B,0);
 if(x)x.forEach((b,j)=>{if(b)a=j+1;if(a<l[j+1])throw Error("sampling branch");});
}
```
