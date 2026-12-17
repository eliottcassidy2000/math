# Exact suffix mass for the Gilbreath fold, without tiles

For a finite edge of nonnegative integer drivers a₀,…,a_(n−1) bounded by K, and every suffix j, compute the minimum

    Σ_(i=j)^n x_i,  x_(i+1)=|x_i−a_i|,

separately for even and odd x_j. Here x_j is **unbounded** and the minimization follows one actual absolute-value orbit, not a matching relaxation or a tiling. All 2(n+1) minima cost O(n(K+1)) arithmetic operations. The method uses ordinary backward DP inside [0,K] and a monotone lower hull outside it.

This gives the strongest suffix-only mass veto in the [previous-edge inequality](https://github.com/eliottcassidy2000/abstract-structures/blob/da80947df07d5ffb3159b3c52a4455295a6b7bb9/research/gilbreath-rooted-previous-edge-height-staircase.md), meaning the one which knows the complete contiguous driver suffix but treats the entering value as free apart from parity. It does not give the exact subset of earlier appends that can reach that entering value. It is therefore not a complete two-append decision criterion.

## On the finite core and above it

Once x_i is in [0,K], all later x_i stay there. Precompute backwards, for every smaller suffix, the cost C_j(x)=x+C_(j+1)(|x−a_j|) for 0≤x≤K, starting with C_n(x)=x. Only the current and next finite array are needed.

Above K the orbit is forced to subtract. For each possible first core-entry time t≥1, its value v must satisfy

    K−a_(t−1) < v ≤ K.

Conversely for any j<t and such v there is a unique initial value producing this entry, and all the intervening values exceed K. Let S_t=Σ_(k<t)a_k and B_t=Σ_(k<t)(k+1)a_k. The initial value is v+S_t−S_j. Summing the affine approach segment plus the finite-core suffix gives its total cost:

    [C_t(v)+t·v+B_t] − j·[v+S_t] − B_j + j·S_j.

Thus each entry pair (t,v) supplies one line in j, and its initial parity is fixed by the parity of v+S_t−S_j. Also insert two virtual candidates at t=n with v=K+1,K+2 and C_n(v)=v. They cover exactly the least expensive histories of each parity that never enter the core: the final value remains above K and increasing it raises every preceding value equally.

## Two monotone hulls, not a scan over entrance times

Process j in decreasing order. Before querying j, insert all entries with t>j, once each. For fixed t insert v in decreasing order; the possible values of v+S_t occupy the interval [K+S_(t−1)+1,K+S_t]. These intervals are disjoint and decrease as t decreases, so inserted line slopes are increasing. Put each line in one of two hulls indexed by (v+S_t) mod 2. The query j also decreases, so a standard deque hull drops the front line whenever its successor is no worse. The requested starting parity p selects hull p XOR (S_j mod 2). Add the common correction −B_j+j·S_j and compare with the minimum within [0,K] of that parity. Every line insertion and removal is amortized constant time, including exact cross multiplication; total arithmetic count is O(n(K+1)). BigInt in the replay avoids rounding at the hull comparisons.

## Strict improvement over the five-position tiles

For the synthetic rooted half-gap word (1,1,1,1,1,1,2,7,6,8,11), the final edge is

    (11,3,1,0,3,0,0,1,0,1,1).

The initial edge and all earlier prefix edges are hole-free. At its first gate the suffix beginning two positions later needs mass at least 10. The [best exact parity-aware segmentation into tiles of at most five positions](https://github.com/eliottcassidy2000/math/blob/183e70db9707bb24aa493b1424b398d62e4c7f9b/research/gilbreath-five-position-parity-tiles-two-append-veto.md) gives only 9. The exact orbit computation gives 11 in **both** parities and passes every gate. Thus every first append up to ceiling 21 leaves the new interval hole-free; literal enumeration confirms this too. These are half-gaps of a synthetic rooted tape, not consecutive-prime data.

## Replay

```js
function sums(a){
 const n=a.length,K=a.reduce((m,x)=>Math.max(m,x),0),M=BigInt(K);
 const S=[0n],B=[0n];for(let i=0;i<n;i++){S.push(S[i]+BigInt(a[i]));B.push(B[i]+BigInt(i+1)*BigInt(a[i]));}
 const hull=[[],[]],head=[0,0], val=(l,j)=>l[0]*j+l[1];
 function put(m,b,par){const L=hull[par], h=head[par];
  if(L.length>h&&L.at(-1)[0]===m){if(L.at(-1)[1]<=b)return;L.pop();}
  while(L.length-h>=2){const [m0,b0]=L.at(-2),[m1,b1]=L.at(-1);
   if((b0-b1)*(m-m1)>(b1-b)*(m1-m0))break;L.pop();}
  L.push([m,b]);
 }
 function get(j,p){const L=hull[p];while(head[p]+1<L.length&&val(L[head[p]+1],j)<=val(L[head[p]],j))head[p]++;
  return val(L[head[p]],j);
 }
 function reg(t,v,F){let w=BigInt(v),u=w+S[t];put(-u,F+BigInt(t)*w+B[t],Number(u&1n));}
 let C=Array.from({length:K+1},(_,i)=>BigInt(i)),out=[];
 reg(n,K+2,M+2n);reg(n,K+1,M+1n);
 for(let i=n;i>=0;i--){
   if(i<n)C=C.map((_,z)=>BigInt(z)+C[Math.abs(z-a[i])]);
   const j=BigInt(i),e=[0,1].map(p=>{let v=get(j,p^Number(S[i]&1n))-B[i]+j*S[i];for(let x=p;x<=K;x+=2)if(C[x]<v)v=C[x];return v;});
   out[i]=e;
   if(i)for(let z=K;z>K-a[i-1];z--)reg(i,z,C[z]);
 }
 return out;
}
const upd=(A,x)=>{const z=[x];for(const a of A)z.push(Math.abs(z.at(-1)-a));return z;};
const ok=A=>{let k=1;for(let i=A.length-1;i>=0;i--){if(A[i]>k)return false;k+=A[i];}return true;};
function cheap(A,p){
 let min=Infinity,cap=A.reduce((a,b)=>a+b,0)+2;
 for(let x=p;x<=cap;x+=2)min=Math.min(min,upd(A,x).reduce((a,b)=>a+b,0));
 return min;
}
function pack(A,i,p){
 if(i===A.length+1)return 0;
 let m=0,q=p;
 for(let k=1;k<=Math.min(5,A.length+1-i);k++){
   const x=cheap(A.slice(i,i+k-1),p);q^=A[i+k-1]&1;
   m=Math.max(m,x+pack(A,i+k,q));
 }
 return m;
}
function check(A){const R=sums(A);for(let i=0;i<=A.length;i++)for(let p=0;p<2;p++)
  if(R[i][p]!==BigInt(cheap(A.slice(i),p)))throw Error([A,i,p]);}
for(let n=0;n<=6;n++)for(let z=0;z<4**n;z++)
 check(Array.from({length:n},(_,i)=>(z>>>(2*i))&3));
let A=[];for(const x of [1,1,1,1,1,1,2,7,6,8,11]){A=upd(A,x);if(!ok(A))throw Error("prefix");}
const U=sums(A);
if(A.join()!=="11,3,1,0,3,0,0,1,0,1,1"||U[2].join()!=="11,11"||Math.min(pack(A,2,0),pack(A,2,1))!==9)throw Error("strict example");
for(let i=0;i<A.length-1;i++)if(U[i+2].some(z=>z<BigInt(A[i]-1)))throw Error("gate");
for(let x=0;x<=21;x++)if(!ok(upd(A,x)))throw Error("renewal");
```
