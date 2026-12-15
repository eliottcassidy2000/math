# Exact named-wheel minima from one ordered state

The goal is to recover the **entire raw lift family** of a wheel chart, not just to pass its folded guard. At the [288 gap, two-anchor mod-68 chart](https://github.com/eliottcassidy2000/math/blob/f6e14e56ff28fc3b93db8dcee58ccc4f5ba96d12/research/gilbreath_288_mod68_three_caps_two_anchor_certificate.md), the uniform 3/5/7 wheel can be replaced by **31 named slot-prime checks**, and there are exactly **384** minimum banks. At the [282 gap, four-anchor mod-52 chart with the 3/5 wheel](https://github.com/eliottcassidy2000/math/blob/2f5962ff0421847755915260a313b9abbbc3783c/research/gilbreath_282_mod52_two_prime_wheel_five_moving_factors.md), the exact price is **45** (one left and 44 right), with **512** minimum banks. These preserve respectively 432 and 184,320 raw lifts. The minima are not lower bounds for verifying the folded guards.

## The one-state minimum algorithm

Given positive incremental residue lifts and exact outer endpoints, write each allowed label as its least-spacing baseline plus M times a quotient k_i. The spacing constraints reduce exactly to k_0=0≤k_1≤...≤k_N=K. At slot i, let B_i(k) be the subset of wheel primes dividing that candidate label. A chosen subset C_i rejects precisely the k with C_i∩B_i(k) nonempty. The full-wheel fiber is nonempty in both fixtures.

Track two values at the end of a prefix: g, the smallest quotient reachable by a prefix passing the **full** wheel, and b, the smallest reachable by a prefix surviving the **chosen** checks but violating at least one full-wheel test. Use infinity if no such prefix exists. The state g depends only on the full wheel, not on any choices. To update b after choosing C_i, take the smallest k with
```
C_i ∩ B_i(k) = empty
and [k ≥ b, or (k ≥ g and B_i(k) ≠ empty)].
```
The first option continues an existing bad prefix, and the second makes a previously good one bad. Conversely each option extends an actual prefix attaining the indicated minimum, because the only inter-slot condition is nondecrease. Thus the minimum bad quotient is sufficient: no information about larger surviving bad values is needed to decide whether a later extension exists.

The dynamic program keeps the cheapest test-bank count and its exact multiplicity for each b. Pricing a choice by its number of slot-prime tests and requiring final b=infinity gives precisely the minimum number of tests preserving the original fiber: a bad prefix reaching any final quotient ≤K can take the fixed endpoint K. There are K+2 states. With a suffix-next array for each subset C_i, both transition options can be read in constant time per state, giving O(N 2^w (K+1)) work for a wheel of w primes. The simple replay scans the quotient states instead, and separately checks small examples by exhaustive enumeration of both paths and banks. Internal exact anchors split the exact raw-fiber problem: costs add and counts of optimum banks multiply, since the other blocks have an actual surviving path.

This is an exact minimum for reproducing a specified monotone input family. An output certificate can be strictly cheaper, as the [moving-support 248 example](https://github.com/eliottcassidy2000/math/blob/88c026fb3ba30a27dee2de69a4a5db5b315ff7f4/research/gilbreath_248_twelve_wheel_checks_moving_support_gluing.md) demonstrates. The one-state test does not discard such extra inputs merely because they happen to fold to a safe row.

## Node.js replay

The test lists are printed as zero-based source coordinates in their respective slices; subtract 264 for the 288-gap convention, subtract 22 for the 282 left block, and leave the 282 right block unchanged.

```js

function minTests(T,M,Q){
 const J=T.length-1,r=[T[0]];for(let i=1;i<=J;i++)r.push(r[i-1]+1+(T[i]-T[i-1]-1)%M);
 const K=(T[J]-r[J])/M,I=K+1,full=(1<<Q.length)-1, bit=m=>m.toString(2).split("1").length-1;
 let good=0,dp=Array.from({length:I+1},(_,k)=>[k===I?0:Infinity,k===I?1n:0n,[]]);
 for(let i=1;i<J;i++){
  const ban=Array.from({length:K+1},(_,k)=>Q.reduce((s,p,j)=>s|(((r[i]+M*k)%p===0?1:0)<<j),0));
  const next=Array.from({length:I+1},()=>[Infinity,0n,[]]);
  for(let bad=0;bad<=I;bad++)if(dp[bad][1])for(let m=0;m<=full;m++){
   let v=I;
   for(let k=0;k<=K;k++)if(!(ban[k]&m)&&(k>=bad||(k>=good&&ban[k]))){v=k;break;}
   const c=dp[bad][0]+bit(m);
   if(c<next[v][0])next[v]=[c,0n,dp[bad][2].concat(m?[[i,m]]:[])];
   if(c===next[v][0])next[v][1]+=dp[bad][1];
  }
  good=ban.findIndex((v,k)=>k>=good&&!v);if(good<0)throw Error("no viable fully checked prefix");
  dp=next;
 }
 return {K,price:dp[I][0],ways:String(dp[I][1]),test:dp[I][2].flatMap(([i,m])=>Q.flatMap((q,j)=>m&(1<<j)?[[i,q]]:[]))};
}

function brute(B,K,q){
 const n=B.length-1,m=1<<q.length,full=m-1;
 const all=Array.from({length:(K+1)**(n-1)},(_,num)=>Array.from({length:n-1},(_,i)=>Math.floor(num/(K+1)**i)%(K+1))).filter(x=>x.every((v,i)=>!i||v>=x[i-1]));
 const ok=(x,a)=>x.every((k,j)=>q.every((p,v)=>!(a[j]>>v&1)||(B[j+1]+k*14)%p!==0));
 const exact=all.filter(x=>ok(x,Array(n-1).fill(full))).length;
 let best=Infinity,C=0;
 for(let k=0;k<m**(n-1);k++){
  let a=Array.from({length:n-1},(_,i)=>Math.floor(k/m**i)%m);
  if(all.filter(x=>ok(x,a)).length!==exact)continue;
  const cost=a.reduce((z,v)=>z+v.toString(2).split("1").length-1,0);
  if(cost<best){best=cost;C=0;}if(cost===best)C++;
 }
 return [best,String(C)];
}
let rng=29;
for(let t=0;t<128;t++){
 const q=[3,5],N=5,B=[101];for(let j=1;j<=N;j++)B.push(B[j-1]+1+((rng=Math.imul(rng,1664525)+1013904223|0)>>>0)%14);
 const K=t%3,T=B.slice();T[N]+=14*K;
 if(q.some(p=>T[0]%p===0||T[N]%p===0))continue;
 const origin=brute(B,K,q);if(!Number.isFinite(origin[0]))throw Error("expected a finite menu");
 // The real tape must stay possible with all checks, just like the prime case.
 const reachable=Array(K+1).fill(false);reachable[0]=true;
 let g=0;for(let j=1;j<N&&g>=0;j++)g=reachable.findIndex((_,i)=>i>=g&&q.every(p=>(B[j]+14*i)%p!==0));
 if(g<0)continue;
 const z=minTests(T,14,q);if(String(origin)!==String([z.price,z.ways]))throw Error("brute mismatch");
}
const C=1294268779,l=1294262657,r=1294271569;
const P=[];for(let x=l;x<=r;x+=2){
 let ok=true;for(let p=3;p*p<=x;p+=2)if(x%p===0){ok=false;break;}if(ok)P.push(x);
}
if(P.length!==413 || P[264]!==C)throw Error("fixture");
const M=minTests(P,68,[3,5,7]);
if(M.K!==15||M.price!==31||M.ways!=="384")throw Error("fixture optimum");
console.log(M);

const P2=[],a=436273291;
for(let x=a-12000;x<=a+12000;x+=2){let ok=true;for(let p=3;p*p<=x;p+=2)if(x%p===0){ok=false;break;}if(ok)P2.push(x);}
const k=P2.indexOf(a),L2=minTests(P2.slice(k-22,k),52,[3,5]),R2=minTests(P2.slice(k,k+247),52,[3,5]);
if(L2.price!==1||L2.ways!=="1"||R2.price!==44||R2.ways!=="512")throw Error("282 chart");
console.log(L2.price+R2.price, String(BigInt(L2.ways)*BigInt(R2.ways)));

```
