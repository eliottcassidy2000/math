# A literal alternating reset at every Rule 30 inverse depth

Let \(F\) be spatial Rule 30 on a two-sided tape. For every \(h\ge1\), the alternating word of length \(5h-1\), starting with 0 when read **right to left**, resets the spatial inverse of \(F^h\) on every incoming state. This gives a sparse-noise law at every depth, lifting [Heraclitus's one-layer guard coupling](https://github.com/eliottcassidy2000/math/blob/85ed081f/05-knowledge/results/heraclitus_rule30_sparse_noise_compound_poisson_20261212.md). Neither result is about the isolated-seed center.

## Alternating strips compose

Rule 30 fixes both alternating tapes. In the inverse pair state, with the left bit as low bit, the maps for the target symbols 0 and 1 are respectively \((0,3,1,3)\) and \((1,2,0,2)\). The read-order words 0101 and 10101 reset their respective alternating phases by direct composition. Each output pair agrees with the matching global alternating fixed point, since that fixed point is one possible boundary.

On a target interval \([a,b]\) alternating with rightmost bit 0, those first four reads determine the preimage bits at \(b-4,b-3\); continuing to the left forces the entire preimage interval \([a-1,b-3]\) alternating, with rightmost bit 1. Starting with rightmost bit 1 uses five reads and instead forces \([a-1,b-4]\), still with rightmost bit 1. Repeat this argument on the successive preimages: after \(h\) layers the fixed interval is \([a-h,b-4h+1]\). For \(b=a+5h-2\) this is exactly \([a-h,a+h-1]\), the full \(2h\)-bit outgoing state of the inverse window. To see that the proof covers all incoming states, \(F^h\) is left-permutive at radius \(h\) by induction on its unique leftmost dependency; every incoming state therefore extends to a preimage of the word by successive unique leftward writes. Disjoint reset occurrences arbitrarily far to the right provide unique spatial inversion almost surely on fair tapes. This literal reset is distinct from the adaptive pair-reusing stop lines in [the earlier multistep bound](https://github.com/eliottcassidy2000/math/commit/3f2fb687).

## Independent sparse flips

Flip each fair iid target bit independently with probability \(e\). Let \(D_{N,h}\) count disagreements in an \(N\)-site window of the two spatial depth-\(h\) preimages, and \(Z_h\) the whole-line damage of one isolated target flip. With \(L=5h-1\), an absolute \(C\) satisfies
\[
 d_{\rm TV}\bigl(\mathcal L(D_{N,h}),\operatorname{CPois}(Ne,\mathcal L(Z_h))\bigr)
 \le C L2^L(e+Ne^2).
\]
The mark is positive by left permutivity and has exponential tails at each fixed depth, since an unaffected reset stops damage.

Translate the observation window by \(h\), so that target symbols are indexed by the source writes they produce. A search to the right for an alternating reset in consecutive disjoint chunks takes an expected \(L2^L\) bits. Unless one of those bits is flipped, exterior noise to the right can be suppressed; noise to the left cannot affect the window. This costs at most \(eL2^L\). Condition on the flip locations inside. Around each flip choose the centered window truncated by the nearest endpoint and halfway to the nearest other flip, with disjoint windows. An auxiliary tape for each flip copies the original bits in its window and fills the complement with independent fresh bits. Such tapes are independent and fair conditional on the locations. If there is a reset on each side of a flip, its damage agrees with the corresponding auxiliary isolated mark. The right reset fixes the incoming state, the left one coalesces, and between the windows there is no damage. Failure at radius \(r\) is bounded by \(2(1-2^{-L})^{\lfloor r/L\rfloor}\). Summing this function over distances to the boundary costs \(O(L2^L)e\), and summing it at half-distances over pairs of flips costs \(O(L2^L)Ne^2\). Replacing the independent marked Bernoulli counts by marked Poisson counts adds at most \(Ne^2\), proving the claim.

At \(e=\lambda/N\) this even allows depth \(h=h_N\) to grow provided \(h2^{5h}/N\to0\). The approximating mark law can change with \(N\); no fixed mark limit is asserted. Positivity gives limiting zero-damage probability \(e^{-\lambda}\) throughout that range.

## Exact depth-two moments

For \(h=2\), the isolated mark satisfies \(\mathbb E Z_2=3539/406\) and \(\mathbb E Z_2^2=9462923/82418\). Multiplying these respectively by \(\lambda\) gives mean and variance of the compound Poisson limit. Its 78 reachable noncoincident unordered state pairs form an absorbing chain. The initial common state is uniform over \(2^{2h}\) possibilities and independent of target symbols still to be read: for fair source bits, any finite set of consecutive target symbols to the left of the state is conditionally uniform given the source suffix, by the triangular left-permutive map. This also gives Haar preservation. The first write differs; then each common fair symbol earns reward \(r=1\) if the two new bits differ and 0 otherwise. Solve the equations \(E=\mathbf E[r+E']\) and \(S=\mathbf E[r+2rE'+S']\), with zero after coincidence, then add the initial unit reward and average over the right state. The reset ensures absorption and invertibility.

The replay verifies the prescribed reset against all incoming states through depth eight, finds shortest lengths 4, 9, 14 at depths one, two, three by subset BFS, and solves the two moment systems with exact integer elimination. Global optimality of \(5h-1\) beyond these three depths is not claimed.

```js

const range=n=>Array.from({length:n},(_,i)=>i);
function transition(h){
 const M=1<<(2*h),core=s=>{
  let w=2*h+1;
  for(let z=0;z<h;z++){
   let t=0;for(let i=0;i<w-2;i++)t|=((((s>>i)&1)^(((s>>(i+1))|(s>>(i+2)))&1))<<i);
   w-=2;s=t;
  }
  return s;
 };
 return [0,1].map(y=>range(M).map(s=>((s<<1)&(M-1))|(y^core(s<<1))));
}
function reset(h,cap=100000){
 const g=transition(h),M=g[0].length,S=(1n<<BigInt(M))-1n;
 const b=range(M).map(i=>1n<<BigInt(i)),images=g.map(a=>a.map(i=>b[i]));
 let Q=[S],W=[""],seen=new Set(Q);
 for(let at=0;at<Q.length&&Q.length<=cap;at++)for(let t=0;t<2;t++){
  let dst=0n;
  for(let i=0;i<M;i++)if(Q[at]&b[i])dst|=images[t][i];
  const word=W[at]+t;
  if((dst&(dst-1n))===0n)return {word,visited:Q.length};
  if(!seen.has(dst)){seen.add(dst);Q.push(dst);W.push(word);}
 }
 return {visited:Q.length};
}
function chain(h){
 const g=transition(h),M=g[0].length;
 const key=(a,b)=>a<b?a*M+b:b*M+a, Q=[],ix=new Map();
 function add(k){if(!ix.has(k)){ix.set(k,Q.length);Q.push(k);}return ix.get(k);}
 const roots=range(M).map(s=>add(key(g[0][s],g[1][s])));
 const T=[];
 for(let i=0;i<Q.length;i++){
  const a=Math.floor(Q[i]/M),b=Q[i]%M;
  T[i]=g.map(f=>{
   const u=f[a],v=f[b];
   return [u===v?-1:add(key(u,v)),(u^v)&1];
  });
 }
 return {roots,T};
}

const abs=a=>a<0n?-a:a,gcd=(a,b)=>b?gcd(b,a%b):abs(a);
function F(a,b=1n){if(b<0n){a=-a;b=-b;}const g=gcd(a,b);return [a/g,b/g];}
const add=([a,b],[c,d])=>F(a*d+b*c,b*d),mul=([a,b],[c,d])=>F(a*c,b*d);
const sum=a=>a.reduce(add,[0n,1n]),show=([a,b])=>a+"/"+b;
function solve(A,B){
 const n=A.length,D=B.reduce((s,[a,b])=>s/gcd(s,b)*b,1n);
 const H=A.map((a,i)=>[...a,B[i][0]*(D/B[i][1])]);
 let prev=1n;
 for(let i=0;i<n-1;i++){
  if(!H[i][i]){let j=i+1;while(j<n&&!H[j][i])j++;if(j===n)throw Error("singular");[H[i],H[j]]=[H[j],H[i]];}
  const p=H[i][i];
  for(let j=i+1;j<n;j++){
   for(let k=i+1;k<=n;k++){
    const x=p*H[j][k]-H[j][i]*H[i][k];if(x%prev)throw Error("fraction free");H[j][k]=x/prev;
   }
   H[j][i]=0n;
  }
  prev=p;
 }
 const s=[];
 for(let i=n-1;i>=0;i--){
  let x=F(H[i][n],D);for(let j=i+1;j<n;j++)x=add(x,mul(F(-H[i][j]),s[j]));
  s[i]=F(x[0],x[1]*H[i][i]);
 }
 return s;
}
function moments(h){
 const {roots,T}=chain(h),n=T.length;
 const A=range(n).map(i=>{
  let a=range(n).map(j=>i===j?2n:0n);
  for(const [j,r] of T[i])if(j>=0)a[j]--;
  return a;
 });
 const E=solve(A,T.map(t=>F(BigInt(t[0][1]+t[1][1]))));
 const B=T.map(t=>sum(t.map(([j,r])=>r?add(F(1n),j<0?F(0n):mul(F(2n),E[j])):F(0n))));
 const S=solve(A,B);
 const avg=v=>mul(sum(roots.map(i=>v[i])),F(1n,BigInt(roots.length)));
 const e=avg(E),s=avg(S);
 return {h,states:n,mean:show(add(e,F(1n))),second:show(add(s,add(F(1n),mul(F(2n),e))))};
}

for(let h=1;h<=8;h++){
 const g=transition(h),n=g[0].length;
 let a=range(n);
 for(let j=0;j<5*h-1;j++)a=[...new Set(a.map(s=>g[j%2][s]))];
 if(a.length!==1)throw Error(["alternating reset",h]);
}
for(let h=1;h<=3;h++)if(reset(h).word.length!==5*h-1)throw Error(["shortest",h]);
console.log(moments(1),moments(2));
```
