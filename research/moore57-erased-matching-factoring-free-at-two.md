# Factoring-free cycle decoding at the smaller Moore determinant read

The two-row Moore resolvent has two previously established single-integer readouts: [at z=2 by primitive Fibonacci divisors](https://github.com/eliottcassidy2000/math/commit/427f0eebf5cc90e4268f0239173227ab7c4ce174), and [at z=3 by factoring-free symmetric rounding](https://github.com/eliottcassidy2000/abstract-structures/commit/0a5d1c1848c086218057bc4a50fd87f9f2fd12e0). For **56-slot derangements**, z=2 also admits a factoring-free greedy decoder. It needs asymmetric rounding and one distinguished layout with one 2-cycle and eighteen 3-cycles. It uses no factorization of the input integer, only exact quadratic comparisons and a fixed exceptional-value check. This recovers the cycle type, not the labels or a Moore completion.

## One-sided digit intervals

Use the same normalization as the z=2 read, namely divide the raw determinant by (2−53)·3^53·(2−7)^1507·(2+8)^1298, then multiply by 20. The resulting integer is the product of cycle factors d_l=ρ^l(1−(−q)^l)^2 with ρ=9+√80, q=1/ρ. After all shorter cycles have been removed put Y=log(D/ρ^N)/(2 log(1−(−q)^m)), where m is the current length, N the remaining slot count and D the remaining integer. Then Y=c_m+E. The tails with the same parity as m make positive contributions, and the opposite-parity tails make negative ones. Each length l>m contributes in magnitude at most

    q^(l−m) (1+q^m)/(1−q^l).

We may use R=(1+q²)/(1−q³) as a uniform bound for the second factor, and q<10/179. For m≥3 there are at most 14 longer opposite-parity cycles and at most 11 longer same-parity cycles. Consequently −4/5<E<1/25, so c_m=floor(Y+4/5).

At m=2 the positive tail is bounded by 14q²R<1/22. For the negative tail, if there are at most 17 odd cycles it is bounded by 17qR. If there are 18 odd cycles and one has length at least 5, they must be precisely seventeen 3-cycles and one 5-cycle. Thus except for the all-three case the negative magnitude is at most (17q+q³)R<21/22. Eighteen 3-cycles leave exactly one 2-cycle in a 56-slot derangement. Outside that exception, c_2=floor(Y+21/22).

## Recognize the exception and compute exactly

The normalized exceptional number is d_2·d_3^18 and has 17-adic valuation 36. The Lucas recurrence S_0=2, S_1=18, S_(l+1)=18S_l−S_(l−1) gives d_l=S_l−2(−1)^l. Reduced modulo 17^5 this verifies for 2≤l≤56: valuation zero if 3 does not divide l; valuation two on multiples of three except at l=51 where it is four. A layout containing a 51-cycle cannot accumulate valuation 36 with its five remaining slots. Otherwise valuation 36 requires eighteen cycles divisible by three; these must all have length three, leaving one length two. Thus the one exceptional scalar is unambiguous. The decoder simply tests equality with that precomputed constant; it need not divide the input by 17.

All comparisons use integer arithmetic. To compare Y with k+p/s, compare D^s with ρ^(Ns)(1−(−q)^m)^(2ks+2p), reversing the inequality when m is even. For m=2 use p/s=1/22 and for m≥3 use 1/5. Represent the algebraic side as u+vρ and compare signs by squaring only when the rational and radical parts have opposite signs. Strip the decoded d_m factors by exact division and continue.

The [Pell double mountains](https://github.com/eliottcassidy2000/math/commit/39b750fd5e2e44d278c314f209317b31e11bbae0) suggested separating a Pell growth term from a smaller error (their prime-wheel admissibility proof is a different problem), the [weighted Lucas delays](https://github.com/eliottcassidy2000/math/commit/e94e21b5ed235a7be70ca4e5b4239ce52f1d1c6d) suggested charging different error mechanisms separately (their delay-code distance is not a determinant bound), and the [dyadic packet reads](https://github.com/eliottcassidy2000/math/commit/1e764be7cc6890790c3e859cdda85e17d3138876) suggested charging an exact mark only at the exceptional packet. The one marked packet here is a product of 19 cycles, not a claim of a valid marked Moore matching.

## Exact replay

Replace the final text call with console.log in Node. The recursion visits 75,547 fixed-point-free cycle types, including the exceptional packet, and checks each decoded type.

```js
const A=18n,n=56,delta=A*A-4n,I=[1n,0n],rho=[0n,1n],q=[A,-1n];
const mul=([u,v],[x,y])=>[u*x-v*y,u*y+v*x+A*v*y];
function pow(x,k){let y=I;while(k){if(k%2)y=mul(y,x);k=Math.floor(k/2);if(k)x=mul(x,x);}return y;}
const sgn=x=>x<0n?-1:x>0n?1:0;
function cmp([u,v],k){const a=2n*(u-k)+A*v,s=sgn(a),t=sgn(v);
return !s||!t||s===t?s||t:s*sgn(a*a-v*v*delta);}
const d=[],banks=[],PR=[];
function v17(x){let v=0;while(x%17n===0n){v++;x/=17n;}return v;}
for(let m=2;m<=n;m++){
 const U=pow(rho,m),V=pow(q,m),eps=m%2?-1n:1n;
 if(U[1]+V[1])throw Error("not rational");
 d[m]=U[0]+V[0]-2n*eps;
 if(v17(d[m])!==(m%3?0:m===51?4:2))throw Error("valuation");
 const S=m===2?22:5,b=[1n-eps*V[0],-eps*V[1]];
 PR[m]=BigInt(S);banks[m]=[];
 for(let N=m;N<=n;N++){
  if(m===2&&N!==56)continue;
  const r=pow(rho,N*S),first=pow(b,2),step=pow(b,2*S);
  let acc=mul(r,first);const T=[];
  for(let k=0;k<Math.floor(N/m);k++){T.push(acc);acc=mul(acc,step);}
  banks[m][N]=T;
 }
}
const ex=d[2]*d[3]**18n;
function decode(D){
 if(D===ex)return [2,...Array(18).fill(3)].join();
 let N=n,out=[];
 for(let m=2;m<=N;m++){
  const T=banks[m][N];let low=0,hi=T.length, x=D**PR[m];
  while(low<hi){
   const k=(low+hi)>>1,c=cmp(T[k],x);
   if(!c)throw Error("boundary equality");
   if(m%2?c<0:c>0)low=k+1;else hi=k;
  }
  const Q=d[m]**BigInt(low);if(D%Q)throw Error("digit");
  D/=Q;N-=m*low;for(let i=0;i<low;i++)out.push(m);
 }
 if(N||D!==1n)throw Error("residual");
 return out.join();
}
let count=0;
function visit(N,m,D,word){
 if(!N){if(word.join()!==decode(D))throw Error("decode "+word);count++;return;}
 for(let j=m;j<=N;j++)if(j===N||N-j>=j)visit(N-j,j,D*d[j],[...word,j]);
}
visit(n,2,1n,[]);if(count!==75547)throw Error("count");text(count);
```
