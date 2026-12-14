# Decode the exact inverse-Pascal cooling budget without rounding the order

The [binary-tail block argument](https://github.com/eliottcassidy2000/math/blob/b6e7328c9c07e85e0769f448be87823fed095051/research/gilbreath_binary_tail_block_certificate_inverse_pascal_20261214.md) charges each stage by submask multiplicity. The [dyadic phase-lane improvement](https://github.com/eliottcassidy2000/math/blob/794b058e9efbc974a254e5b43dd6578f17a1bda4/research/gilbreath_binary_tail_dyadic_phase_lane_block_certificate.md) rounds the inverse order up to a power of two, then chooses the worse lane phase. We can optimize the number of ones over **every admissible length-k Newton boundary** exactly, without rounding the order or enumerating 2^k boundaries. This is the same sum/product distinction as in [weighted Newton supports](https://github.com/eliottcassidy2000/math/blob/94265ddfeb5a9fd8a3f2848f91bdd1f9b977f5d9/research/ramanujan_gilbreath_weighted_newton_minimum_subword_circuit.md), but here it prices ordinary coset distance with both bit values allowed.

## An exact weighted decoding recurrence

On a prospective cooling interval, the kth aligned future edge parity w satisfies the causal equation Δ^k w=b, with b the original edge parity and the first k bits unconstrained. Pick the particular solution w0 with first k bits zero. Differences are exactly the solutions of Δ^k v=0. They are periodic with period P, the smallest power of two at least k (take P=1 when k=0): extend by the monic recurrence, then Δ^P=I+shift^P annihilates every such difference. Aggregate the votes in w0 by residue mod P. For each address take its majority bit as target x, the absolute difference of its vote counts as weight, and add the minority count as a fixed baseline. Minimizing the actual number of ones now reduces to weighted distance from x to C_k^P=ker(Δ^k) on the P-cycle.

For P=2M there is only **one** recursive call:

* If k<=M, every codeword is (u,u), with u in C_k^M. Combine each pair of weighted target bits into a single majority bit with vote-difference weight; accumulate the smaller mismatch cost as baseline.
* If k>M, codewords are (u,u xor v), with u free and v in C_(k−M)^M, because Δ^M=I+shift^M. Optimizing u locally costs zero if v matches the pair-target XOR, otherwise the smaller of the two weights. Recurse on the pair XORs with the smaller weights.

The bases k=0 and k=P are the zero and full codes. This decoder is linear in P once the particular solution's votes have been formed. It allows unequal observation prices and erased positions. The causal solution itself need only visit the submasks of k at each position; no search over sign words is performed. Exhaustive initial-bit comparison on 3,611 small interval instances returned exactly the same minima.

## Spend the result on actual blocks

Suppose the kth edge is binary from coordinate A and all half-gaps and half-driver heights are bounded by H. Compute the exact minimum over the parity solutions on [A,t]. When it reaches H−1, every admissible kth edge supplies at least H−1 ones there. Those ones cool the (k+1)st edge from height at most H to a binary height, which then remains binary through the end, and the wall fold with old height 1 returns 1. This gives the new A=t. The minimum is nondecreasing in t, so a threshold can be found by binary search. The optimization is exact for this relaxed linear parity model; it need not be exact for all future integer tapes. The certified block is robust to every choice of even gaps in the cap.

| Prime at fixed prefix | Full gap cap | Certified appends | End of genuine block | Largest genuine gap |
|---:|---:|---:|---:|---:|
| 84,047 | 72 | 69 | 84,793 | 40 |
| 84,047 | 128 | 46 | 84,509 | 36 |
| 38,873 | 72 | 38 | 39,241 | 32 |
| 38,873 | 128 | 25 | 39,139 | 32 |

In particular the same 72-cap fixture advances from 22 with submask charging, through 66 with dyadic lanes, to 69 with exact order. This certifies all heights in each listed block without reading their new wall heights. An all-depth theorem still needs recurring such old tails and genuine gap control.

```js
function distance(x,w,k){
 const P=x.length;if(k===0){let q=0;for(let i=0;i<P;i++)q+=x[i]*w[i];return q;}
 if(k===P)return 0;
 const M=P/2,y=new Uint8Array(M),v=new Int32Array(M);let off=0;
 if(k<=M){
  for(let j=0;j<M;j++){const a=x[j]*w[j]+x[j+M]*w[j+M],b=w[j]+w[j+M]-a;
   y[j]=+(b<a);v[j]=Math.abs(a-b);off+=Math.min(a,b);}
  return off+distance(y,v,k);
 }
 for(let j=0;j<M;j++){y[j]=x[j]^x[j+M];v[j]=Math.min(w[j],w[j+M]);}
 return distance(y,v,k-M);
}
function prefixMin(b,A,k){
 let P=1;while(P<k)P*=2;
 const s=[];for(let j=k;j;j=(j-1)&k)s.push(j);
 const a=new Uint8Array(b.length-A);
 for(let t=k;t<a.length;t++){let v=b[A+t]&1;for(const j of s)v^=a[t-j];a[t]=v;}
 return len=>{
  if(len<=k)return 0;
  const w0=new Int32Array(P),w1=new Int32Array(P);
  for(let j=0;j<len;j++){if(a[j])w1[j%P]++;else w0[j%P]++;}
  const x=new Uint8Array(P),w=new Int32Array(P);let off=0;
  for(let j=0;j<P;j++){x[j]=+(w1[j]>w0[j]);w[j]=Math.abs(w1[j]-w0[j]);off+=Math.min(w1[j],w0[j]);}
  return off+distance(x,w,k);
 };
}
function certify(b,H){
 let A=0;for(let t=0;t<b.length;t++)if(b[t]>1)A=t+1;
 let out=[A];if(H<=1)return out;
 for(let k=0;;k++){
  const m=prefixMin(b,A,k),U=b.length-A;if(m(U)<H-1)break;
  let L=0,R=U;while(R-L>1){const x=(R+L)>>1;if(m(x)>=H-1)R=x;else L=x;}
  A+=R-1;out.push(A);
 }
 return out;
}
function bank(endpoint){
 let c=new Uint8Array(endpoint+1),p=[];for(let i=2;i<=endpoint;i++)if(!c[i]){p.push(i);for(let j=i*i;j<=endpoint;j+=i)c[j]=1;}
 if(p.at(-1)!==endpoint)throw Error("not prime");
 let D=[1];for(let i=2;i<p.length;i++){let a=[p[i]-p[i-1]];for(const d of D)a.push(Math.abs(a.at(-1)-d));D=a;}
 if(D.pop()!==1)throw Error("wall");return D.map(v=>v/2);
}
function bruteTest(){
 let z=53;const rng=()=> (z=(Math.imul(z,1664525)+1013904223)>>>0)>>>12;let checks=0;
 for(let k=0;k<=8;k++)for(let rep=0;rep<50;rep++){
 const n=k+1+rng()%15,b=Array.from({length:n},()=>rng()&1),m=prefixMin(b,0,k);
 for(let L=k+1;L<=n;L++){
 let min=L;for(let a=0;a<2**k;a++){const u=Array.from({length:k},(_,i)=>a>>i&1);
  for(let j=k;j<L;j++){let v=b[j];for(let q=k;q;q=(q-1)&k)v^=u[j-q];u.push(v);}
  min=Math.min(min,u.reduce((x,y)=>x+y,0));}
 if(min!==m(L))throw Error('decoder');checks++;
 }}return checks;
}
function upcoming(p,k){
 const S=new Uint8Array(p+20000),ps=[];for(let i=2;i<S.length;i++)if(!S[i]){if(i>=p)ps.push(i);for(let j=i*i;j<S.length;j+=i)S[j]=1;if(ps.length>k)break;}
 if(ps.length!==k+1||ps[0]!==p)throw Error("range");return [ps.at(-1),Math.max(...ps.slice(1).map((q,i)=>q-ps[i]))];
}
if(bruteTest()!==3611)throw Error("replay count");
for(const [p,H,k,q,g] of [[84047,36,69,84793,40],[84047,64,46,84509,36],[38873,36,38,39241,32],[38873,64,25,39139,32]]){
 if(certify(bank(p),H).length-1!==k||upcoming(p,k).join()!==[q,g].join())throw Error("prime block");
}
```
