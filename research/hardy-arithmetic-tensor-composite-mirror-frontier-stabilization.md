# Composite mirror-half frontiers eventually forget the order penalty

[Riemann's 21-clock](https://github.com/eliottcassidy2000/math/blob/a8336497b8aedbb1da339409f5e9178173239eb4/research/riemann-arithmetic-tensor-composite-order-flips-mass-frontier.md) changes its two-budget frontier when the integral mass changes. **For every odd cyclic clock of size n≥13, at m≥(n+3)/2 the full one-mark-per-half frontier is exactly the signed-residue record frontier**, for any two unit marks. On the 21-clock with absolute marks 1 and 2, stabilization occurs much sooner:
```
mass 2:          7
mass 3:          5,7,10
mass 4:          5,6,7,9,10
every mass ≥5:   5,6,7,8,9,10
```
This uses the [mirror-half one-outlier theorem](https://github.com/eliottcassidy2000/math/blob/6f22e25a94fa03cb739516addaeaac745b82db5c/research/littlewood-arithmetic-tensor-mirror-halves-all-mass-pareto.md) for full coverage of Pareto choices; the comparison below directly orders all one-outliers. No assertion is made about arbitrary partitions into actual doubling orbits.

## Order-sensitive comparison

Put t=m−1, q=ord(d) for a nonzero pair distance d, and j=|kd|ₙ for its signed representative at the omitted unit mark k. Up to a common additive constant, the cost on that half is
```
− n/(2q) log(1+t^(−q)) + (1/2) log(t²+1+2t cos(2πj/n)).
```
The gain from the first term is strictly larger for smaller q. When two distances have the same order, larger j always wins. The only other comparison that could reverse the signed-residue order is when a **smaller** j has the **smaller** order q. Its extra baseline gain is at most n t^(−q)/(2q).

In that potentially reversing comparison, q is a proper divisor, so n≥3q and q≥3. The smaller j equals un/q for some 1≤u≤(q−1)/2. The cosine drop from that j to any larger j is at least its forward one-step drop
```
2 sin(π/n) sin(2πu/q+π/n) ≥ 16/(3qn).
```
Indeed the midpoint angle stays at least 2π/(3q) from both 0 and π, and sin x≥2x/π on [0,π/2]. For the logarithmic omission term the corresponding gain is at least t/(t+1)² times this cosine drop, by the mean-value theorem. Therefore it outruns the order penalty if
```
t^(q+1)/(t+1)² > 3n²/32.
```
At t≥(n+1)/2 the left side is at least (4/9)t^(q−1), which exceeds 3n²/32. Thus the signed-residue order holds on each half separately, so their joint nondominated set is the ordinary record set. The proof is uniform in the two unit marks and also gives a sharper sufficient threshold per lower order q.

## The sharper 21-clock threshold

Its nonzero orders are 3,7,21. At t≥4, competing order q=7 already satisfies the preceding sufficient condition (at t=4 its left side is 65536/25 and it is increasing). For q=3 the smaller distance at a unit mark must be j=7. If it can lose, the other j is ≥8. The cosine drop at that step is cos(5π/21)−1/2>1/5, using cos x≥1−x²/2 and π<22/7. The derivative bound for the log term is stronger here: its denominator is at most t²−t+1 over that interval. The omission gain exceeds t/[5(t²−t+1)], which is larger than 7/(2t³) when t≥4 (at 4 check 256/13>35/2; from 5 on use t²−t+1<t²). Thus the pure record order holds at every mass ≥5. At marks 1 and 2 on the 21-clock it gives {5,6,7,8,9,10}. The small masses in the table are verified by exact rational enclosures below. Using the elementary bounds 333/106<π<355/113 and alternating cosine Taylor bounds at angles in [0,π], the two costs are ordered by disjoint intervals for
```
(t²+1+2t cos(2πj/n)) /(1+t^(−q))^(n/q).
```

The comparison distinguishes arithmetic additive-order information from the asymptotic signed multiplication wedge. It is local to the marked formal two-half observer and does not establish a prime-gap estimate.

```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
const q=(n,d=1n)=>{n=BigInt(n);d=BigInt(d);const g=gcd(n<0n?-n:n,d);return[n/g,d/g];};
const mul=([a,b],[c,d])=>q(a*c,b*d), add=([a,b],[c,d])=>q(a*d+b*c,b*d);
const lt=([a,b],[c,d])=>a*d<c*b;
function cosTaylor(x,k){let row=q(1),sum=row;
  for(let i=1;i<=k;i++){row=mul(row,mul(mul(x,x),q(-1,(2*i-1)*(2*i))));sum=add(sum,row);}
  return sum;
}
const n=21,h=10, abs=x=>Math.min(x%n,n-x%n);
function interval(j,d,t){
 const lo=cosTaylor(mul(q(355,113),q(2*j,n)),11);
 const hi=cosTaylor(mul(q(333,106),q(2*j,n)),12);
 const o=BigInt(n)/gcd(BigInt(n),BigInt(d)),e=BigInt(n)/o,k=BigInt(t),z=k**o;
 const ratio=q(z**e,(z+1n)**e),f=x=>mul(add(q(k*k+1n),mul(q(2n*k),x)),ratio);
 return [f(lo),f(hi)];
}
for(const [t,expected] of [[1,'7'],[2,'5,7,10'],[3,'5,6,7,9,10'],[4,'5,6,7,8,9,10']]){
 const a=Array.from({length:h},(_,i)=>i+1).map(d=>[d,interval(d,d,t),interval(abs(2*d),d,t)]);
 function better(I,J){if(lt(I[1],J[0]))return true;if(lt(J[1],I[0]))return false;throw Error("overlap");}
 const F=a.filter(([d,v,w])=>!a.some(([e,x,y])=>e!==d&&better(x,v)&&better(y,w))).map(r=>r[0]);
 if(F.join()!==expected)throw Error(F);console.log(t+1,F);
}
```
