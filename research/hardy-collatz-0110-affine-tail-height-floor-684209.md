# Affine tails raise the fifth-split odd-height floor to 6.84209199

The [two-probe forward odd-height screen](https://github.com/eliottcassidy2000/math/blob/a13d6d180ac512625f491073fb90a4764b9248ff/research/collatz-0110-paired-forward-odd-height-floor-1221-over-200.md) gives 6.105 on the least-gap target-adjacency chart, using componentwise affine inequalities. Relax the intercept requirement without forgetting it: let each affine cylinder certify its entire tail starting at the exact point where the inequality becomes true. Dispose of the finitely many small exceptions using the already checked [144/1440 descent census](https://github.com/eliottcassidy2000/math/blob/9c2bd54bda65a6b748e81ac2877dbdd14e8dc2f0/research/hardy-collatz-144-1440-fifth-split-rank-fence.md). Then any hypothetical cycle in this chart has an **odd** site of height at least
```
(2821110062165 / 412316885755) · m > 6.84209199 · m.
```
This is a necessary cycle shape for a named chart, not a global bound on cycle heights or a proof of convergence.

## Keep the threshold, not every low intercept

Use the same two named seeds m=25339+24576t and p=45217+49152t. Along a fixed parity cylinder write the current site as x+a s, with minimum m+b s. When a<b, the whole tail starting at s≥ceil((x−m+1)/(b−a)) is strictly below the minimum, even if the site is even. If a=b and x<m, descent holds on the entire cylinder. For an already known odd site and test cap A/Q, if aQ>Ab the tail starting at s≥ceil((Am−Qx)/(Qa−Ab)) reaches the cap. Equality of slopes is a whole-cylinder high witness only if the intercept inequality also holds. Thresholds are clamped to zero. Before parity is determined, the test may still use descent, but never high exit. The unresolved part below a finite threshold contributes just its largest possible t to the bounded-exception ledger.

At 11 binary splits every cylinder has a descent or odd-height certificate above its own threshold. The largest parameter needing a separate check is 16,776,704. It is on t=512s, where the second probe at step 22 reads the actual odd site 154709+86093442s, over the minimum 25339+12582912s. The ratio increases strictly toward 14348907/2097152; using s≥32768 gives the displayed rational. All t<2^24 are already excluded in the independent finite replay (t=0 by rank, every other by strict descent). This is why the asymptotic slope is useful, but cannot be substituted for the genuine finite height ratio. The older [1440 hidden slot](https://github.com/eliottcassidy2000/math/blob/e80bae02d406cef5f7f00f7dad8a73a6bc38c769/05-knowledge/results/prime_quotient_collatz_branch_code_20261201/README.md) is another example where the smaller register becomes exact only when the missing address information is retained.

## Tail certificate replay

```js
const abs=n=>n<0n?-n:n;
const ceil=(n,d)=>n<=0n?0n:(n+d-1n)/d;
const m0=25339n,m1=24576n,p0=45217n,p1=49152n;
function cover(cap=6500n,D=22,Q=1000n){
let L=[[0n,m0,m1,m0,m1,p0,p1]], stats=[],T=-1n,max=null;
function probe(x,a,m,b){
 while(true){
  // Report a sufficient tail cutoff for a known event.
  if(a<b)return [ceil(x-m+1n,b-a)];
  if(a===b&&x<m)return [0n];
  if(a%2n)return [null,x,a];
  if(x%2n&&a*Q>cap*b)return [ceil(cap*m-x*Q,a*Q-cap*b)];
  if(x%2n&&a*Q===cap*b&&x*Q>=cap*m)return [0n];
  if(x%2n){x=(3n*x+1n)/2n;a=3n*a/2n;}else{x/=2n;a/=2n;}
 }
}
for(let d=0;d<=D&&L.length;d++){
 const S=1n<<BigInt(d),next=[];
 for(const [t,m,b,x,a,y,j] of L){
 const A=probe(x,a,m,b),B=probe(y,j,m,b);
 if(A[0]!==null||B[0]!==null){
 const s=A[0]===null?B[0]:B[0]===null?A[0]:A[0]<B[0]?A[0]:B[0];
 if(s&&t+S*(s-1n)>T){T=t+S*(s-1n);max=[t,S,s];}
 }else if(d<D)for(let v=0n;v<=1n;v++)next.push([t+S*v,m+b*v,b*2n,A[1]+A[2]*v,A[2]*2n,B[1]+B[2]*v,B[2]*2n]);
 else next.push([t,m,b,x,a,y,j]);
 }
 stats.push(next.length);L=next;
 if(L.length>1000000)break;
}
return {cap:String(cap),T:String(T),max:max?.map(String),stats,N:L.length};
}
const a=154709n+86093442n*32768n,b=25339n+12582912n*32768n, r=cover(a,11,b);
if(a!==2821110062165n||b!==412316885755n||r.N!==0||
   r.T!=="16776704"||r.max.join()!=="0,512,32768"||
   r.stats.join()!=="2,4,4,2,2,2,4,4,2,2,2,0")throw Error(JSON.stringify(r));
```
