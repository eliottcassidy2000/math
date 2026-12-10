# Erdős #7: an early prime square is forced in the shallow 3×5 branch

**PROVED, conditional, with exact integer replay.** Let \(Q\) be the least common multiple of a hypothetical finite covering system with distinct odd moduli greater than one. If \(v_3(Q)\le2\) and \(v_5(Q)\le1\), then:

1. Some prime in \(\{7,11,13,17,19\}\) has its square dividing \(Q\).
2. If \(49\nmid Q\), then \(17\cdot19\cdot23\mid Q\).
3. If neither \(49\) nor \(121\) divides \(Q\), then also \(29\cdot31\cdot37\mid Q\).
4. If neither \(343\) nor \(121\) divides \(Q\), then \(17\mid Q\).

There is no restriction on the number of other primes or their exponents. These are extra depth restrictions beyond [the known \(45\mid Q\)](https://arxiv.org/html/2611.15110v1) and the [shallow \(7\cdot11\cdot13\mid Q\) test](erdos7_force_7_11_13_shallow_towers_erdos_20261210.md). The unrestricted [Erdős #7](https://conjectures.io/problems/erdos7-erdos-7) remains open.

## A depth cap is used twice, at different stages

Normalize to the [same 9×5 seed](erdos7_33_prime_exclusion_shallow_towers_erdos_20261210.md), preserving coverage, distinctness, and every prime-power bound at primes \(\ge7\). Use uniform measure on the normalized survivors and let \(H\) be their [equal-cap hinge envelope](erdos7_nine_by_five_exact_hinge_erdos_20261210.md). At a later prime \(p\), write \(c_p=(1-\delta_p)^{-1}\). As in the shallow comparison, the loss is bounded by \(c_p\,\mathbf E[Z_pH(\delta_p/Z_p)]\). With an allowed depth \(K_p\in\mathbb N\cup\{\infty\}\), replace the two pieces of the old bound as follows:

* For **earlier** \(q<p\), use independent \(T_q\) with tail \(\mathbf P(T_q\ge j)=c_q/q^j\) and replace \(T_q\) by \(\min(T_q,K_q)\) in the divisor-count factor. The conditional comparison holds since actual exponents cannot exceed \(K_q\); the tail bound applies up to \(K_q\) and both variables vanish above that depth.
* For the **current** prime, there are at most \(K_p\) positive powers in any tier. Their reciprocal weight is \((1-p^{-K_p})/(p-1)\), rather than \(1/(p-1)\). Thus \(Z_p=V_p(1-p^{-K_p})/(p-1)\) with \(V_p=\prod_{q<p}(1+\min(T_q,K_q))\).

Both are needed for the early-square estimate. The first change alone does not pay for the shorter list of powers at the cap's *own* distortion stage. For fixed \(p\), including additional allowed primes only increases the later scalar divisor-factor bounds, and added stages are nonnegative. Thus sum over every prime \(\ge7\) except the explicitly omitted prime (use omitted label 0 for none). Possible omitted primes within a capped list need no special treatment.

The full moments of each capped factor are exact:
\[
 \mathbf E(1+\min(T_q,K_q))^r
 =1+c_q\sum_{j=1}^{K_q}\frac{(j+1)^r-j^r}{q^j}\qquad(r=1,3).
\]
The transition at \(T_q=K_q\) uses the **entire** geometric tail: its mass is \(c_q/q^{K_q}\), not just the exact-level mass. This preserves the first and third moments used to charge omitted paths. Unlimited factors use the closed moments from the previous certificate.

## Integer certificate

Use \(\delta_p=0.28,0.33,0.34,0.40\) on the successive intervals ending just before \(25,100,2000,100001\); beyond \(10^5\), use \(1/2\). All caps in this note are below \(10^5\). The previous cubic tail estimate \(t^2H(t)\le80/27\) and [Rosser comparison](https://arxiv.org/html/2611.15110v1#S2) apply unchanged beyond \(10^5\), with initial third moment adjusted to the caps. Below \(10^5\), discard no probability without charging it: keep downward rounded masses with \(V\le512\), track the upper-rounded full first and third moments, and charge the missing paths by the cheaper of the two valid moment bounds. Normalize to units of \(10^{-24}\). The replay checks each exact total and verifies that it is less than one; a covering requires total loss at least one.

| Omitted prime | Depth caps (other depths unrestricted) | Total, rounded upwards |
|---:|:---|---:|
| none | \(7,11,13,17,19\) at depth 1 | 0.989282 |
| 17 | \(7\) at depth 1 | 0.891653 |
| 19 | \(7\) at depth 1 | 0.926419 |
| 23 | \(7\) at depth 1 | 0.979870 |
| 29 | \(7,11\) at depth 1 | 0.956025 |
| 31 | \(7,11\) at depth 1 | 0.966861 |
| 37 | \(7,11\) at depth 1 | 0.993439 |
| 17 | \(7\) at depth 2, \(11\) at depth 1 | 0.979583 |

Run in Node.js:

```js
const Y=100000, M=512, E=7, W=10n**24n;
const composite=new Uint8Array(Y+1), primes=[];
for(let x=2;x<=Y;x++) if(!composite[x]){
 primes.push(x);
 if(x*x<=Y)for(let j=x*x;j<=Y;j+=x)composite[j]=1;
}
if(primes.length!==9592)throw Error('prime sieve');
const b=BigInt(primes.length-1);
if(11n**9n>=b*4n**9n)throw Error('log lower bound');
const cd=(n,d)=>(n+d-1n)/d;
const lines=[[42n,17n,16n],[39n,14n,16n],[23n,6n,16n],
 [20n,5n,17n],[14n,3n,17n],[6n,1n,17n]];
function run(missingPrime, capped, schedule){
 let V=new Map([[1,W]]), m1=W,m3=W,total=0n;
 for(const pp of primes) if(pp>=7&&pp!==missingPrime){
  const p=BigInt(pp), h=BigInt(schedule(pp)), c=1000n-h;
  const s=p-1n, K=capped[pp]??0, P=K?p**BigInt(K):1n;
  const aZ=K?(P-1n)/s:1n,bZ=K?P:s;
  let keep1=0n,keep3=0n,score=0n;
  for(const [r,w] of V){
   const x=BigInt(r);keep1+=x*w;keep3+=x*x*x*w;
   let top=0n;
   for(const [a,l,u] of lines){const v=u*(1000n*a*x*aZ-l*h*bZ);if(v>top)top=v;}
   score+=w*top;
  }
  if(keep1>m1||keep3>m3)throw Error('moment bounds');
  const first=cd((m1-keep1)*42000n*aZ,17n*c*bZ);
  const third=cd((m3-keep3)*80n*1000000000n*aZ**3n,27n*c*h*h*bZ**3n);
  total+=cd(score,272n*c*bZ)+(first<third?first:third);
  const L=K||E, B=BigInt(K||E+1), den=c*p**B;
  const w=[(c*p-1000n)*p**(B-1n)];
  for(let e=1;e<=L;e++)w.push(K===e?1000n:1000n*s*p**(B-BigInt(e)-1n));
  const N=new Map();
  for(const [r,v] of V)for(let e=0;e<=L;e++){
   const j=r*(e+1);if(j<=M)N.set(j,(N.get(j)??0n)+v*w[e]);
  }
  V=new Map();
  for(const [j,v] of N)if(v>=den)V.set(j,v/den);
  if(K){let t1=0n,t3=0n; for(let j=1n;j<=BigInt(K);j++){const w=p**(BigInt(K)-j);t1+=w;t3+=(3n*j*j+3n*j+1n)*w;}
  m1=cd(m1*(den+1000n*t1),den);m3=cd(m3*(den+1000n*t3),den);}
  else {m1=cd(m1*(c*s+1000n),c*s);m3=cd(m3*(c*s**3n+1000n*(7n*p*p-2n*p+1n)),c*s**3n);}
 }
 const tail=cd(640n*m3,27n*b*b*81n*6n);

 return [missingPrime,total.toString(),tail.toString(),(total+tail).toString()];
}

const schedule=p=>p<25?280:p<100?330:p<2000?340:400;
const cases=[[0,{"7":1,"11":1,"13":1,"17":1,"19":1},"989281247830864114941105"],[17,{"7":1},"891652104043396103620374"],[19,{"7":1},"926418333085811585066753"],[23,{"7":1},"979869429151766351809588"],[29,{"7":1,"11":1},"956024643678723449100213"],[31,{"7":1,"11":1},"966860479013106131758353"],[37,{"7":1,"11":1},"993438824326877964676047"],[17,{"7":2,"11":1},"979582502838362575390031"]];
for(const [missing,caps,expected] of cases){
 const row=run(missing,caps,schedule);
 if(row[3]!==expected||BigInt(expected)>=W)throw Error('certificate mismatch');
 console.log(JSON.stringify(row));
}
```

## Transfer ledger

Anchor: the shallow seed and infinite prime-tail proof. Niche: [truncated-valuation recurrences](session95_niche_recurrences_20261029/audit/AUDIT.md) prompted distinguishing a genuine local cap from killing or discarding a term. Wildcard: the ongoing cube-free record discussion distinguishes the current depth from the later accumulated product budget. Here the cap changes both the new stage's load and the history seen by future stages. No representation-count estimates enter the proof. The case of deeper 3- or 5-towers remains separate.
