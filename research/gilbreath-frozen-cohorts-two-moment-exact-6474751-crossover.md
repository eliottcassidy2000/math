# Two incoming moments first certify the 0-hit lead at 6,474,751

The [sharp mean-and-variance envelope](https://github.com/eliottcassidy2000/math/blob/c62d5b6b8cc313538234c4a38e0aa2a5067122fe/research/littlewood-gilbreath-sharp-two-incoming-moment-clearance.md) left the first certification of frozen cohort 0 over cohort 1 beyond 200,000. It occurs **exactly at prime 6,474,751**. At the preceding prime 6,474,737, the sharp two-moment intervals still overlap. For comparison, the [actual count crossover](https://github.com/eliottcassidy2000/math/blob/77ef2c59f41c061ef2c7e38329858e7513ff0d1c/research/gilbreath-frozen-cohorts-all-crossovers-final-order.md) is 33,331; the [third-moment certificate](https://github.com/eliottcassidy2000/math/blob/a6ff2e8fb5104950235e561c706ae46322fcf13c/research/gilbreath-frozen-cohorts-sharp-third-moment-crossovers.md) first works at 184,523.

## Why two sign checks certify the exact first cutoff

Recompute the incoming integer weights at 359. The sharp lower three-point law for cohort 0 is supported on {9,10,11}, and the sharp upper law for cohort 1 on {0,9,10}. Their total-clearance comparison, after clearing the two moment denominators, is Σ c_j f_j, where f_j is the clean-tail clearance probability for j named sites. The replay verifies that only c₀,c₉,c₁₀,c₁₁ are nonzero, with signs (−,−,+,+). Divide by f₉ at cutoffs where it is positive. The [clean-tail TP₂ property](https://github.com/eliottcassidy2000/math/blob/77ef2c59f41c061ef2c7e38329858e7513ff0d1c/research/gilbreath-frozen-cohorts-all-crossovers-final-order.md) makes both f₁₀/f₉ and f₁₁/f₉ nondecreasing, and makes f₀/f₉ nonincreasing. Thus the signed expression can cross zero only once. If f₉=0, then f₁₀=f₁₁=0 and c₀ f₀ is negative. No earlier positive certificate can be missed.

There is no need to carry a rapidly growing CRT denominator through 443,077 primes. Instead set S=2^80, round **down** after each recurrence on the integer approximations to S f_j, and propagate an error bound of one extra integer unit per step. Each update is a convex combination, so the old maximum error does not amplify. For the signed linear comparison use the lower endpoint on positive coefficients and the upper endpoint on negative ones, and vice versa for its other endpoint. At 6,474,737 the whole interval is negative, and at 6,474,751 the whole interval is positive. All steps are BigInt integer operations and the sieve also verifies prime adjacency.

## Replay
```js
const U=[338,344,345,347,348,350,354,357,359,362,363];
const frozen=[[0,48550776],[1,1289040],[32,11634408],[33,225360],[256,2427384],[288,764856],[512,7704984],[513,201840],[544,763032],[768,512136],[800,78504]];
const E=[0,30,62,99,137,167,215,245,275,305,335,365],P=[],X=6474751,V=new Uint8Array(X+1);
for(let p=2;p<=X;p++)if(!V[p]){P.push(p);for(let j=p*p;j<=X;j+=p)V[j]=1;}
const pc=n=>{let v=0;while(n){n&=n-1;v++;}return v;};
const full=(1<<U.length)-1;
const aOf=p=>p-new Set(E.map(x=>x%p)).size;
const legal=p=>U.reduce((m,u,i)=>m|((E.some(e=>(u-e)%p===0)?0:1)<<i),0);
let A=Array(full+1).fill(1n);
for(let p of P)if(p>223&&p<=359){
 const a=aOf(p),b=legal(p);
 A=A.map((v,s)=>v*BigInt(a-pc(s&b)));
}
const W=Array.from({length:4},()=>Array(U.length+1).fill(0n));
for(const [cleared,wt] of frozen){
 const m=full^cleared,Z=A.slice();
 for(let b=1;b<=full;b<<=1)if(b&m)
   for(let s=m;;s=(s-1)&m){if(!(s&b))Z[s]-=Z[s|b];if(!s)break;}
 for(let s=m;;s=(s-1)&m){W[pc(cleared)][pc(s)]+=BigInt(wt)*Z[s];if(!s)break;}
}

function extremum(w,N,reflect){
 let z=0n,m=0n,v=0n;
 for(let j=0;j<=N;j++){const t=BigInt(reflect?N-j:j);z+=w[j];m+=t*w[j];v+=t*t*w[j];}
 const K=v/m<BigInt(N)?v/m:BigInt(N-1), k=Number(K),d=K*(K+1n);
 const hi=K*(v-K*m),mid=(K+1n)*((K+1n)*m-v),T=j=>reflect?N-j:j;
 return {d,sp:[[T(0),z*d-hi-mid],[T(k),mid],[T(k+1),hi]]};
}
const A0=extremum(W[0],11,true),A1=extremum(W[1],10,false), N=Number(A0.sp.reduce((s,[j,a])=>s+a,0n))/Number(A0.d);
const K=Array(12).fill(0);
for(let [i,c]of A0.sp)K[i]+=Number(c)/Number(A0.d)/N;
for(let [i,c]of A1.sp)K[i]-=Number(c)/Number(A1.d)/N;

const C=Array(12).fill(0n);
for(const [i,c] of A0.sp)C[i]+=c*A1.d;
for(const [i,c] of A1.sp)C[i]-=c*A0.d;
const L=Array(12).fill(0n),scale=1n<<80n;L[0]=scale;
let steps=0n,out=[];
for(const p of P)if(p>359){
 steps++;const a=BigInt(p-12);
 for(let j=11;j>0;j--){const k=BigInt(j);L[j]=((a-k)*L[j]+k*L[j-1])/a;}
 if(p===6474737||p===6474751){
  const center=C.reduce((s,c,j)=>s+c*L[j],0n);
  const low=center+steps*C.reduce((s,c)=>s+(c<0n?c:0n),0n);
  const high=center+steps*C.reduce((s,c)=>s+(c>0n?c:0n),0n);
  if((p===6474737&&high>=0n)||(p===6474751&&low<=0n))throw Error(p);
  out.push([p,String(steps),String(low),String(high)]);
 }
}
if(out.length!==2||P.at(-2)!==6474737||P.at(-1)!==6474751||
 C.map(x=>x<0n?-1:x>0n?1:0).join()!=="-1,0,0,0,0,0,0,0,0,-1,1,1")throw Error("certificate");
console.log({out,C:C.map(x=>x.toString())});
```
This compares the optimal summaries among all count laws with the two prescribed moments. The extremal laws need not arise from actual CRT phases. The result is about divisor-cover completions, not endpoint primality.
