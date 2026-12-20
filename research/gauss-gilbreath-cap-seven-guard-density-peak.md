# Exact maximum unconditional CRT guard density for cap-seven nine-runs

Compare all full wheels through prime Y: a phase succeeds when every marked offset avoids the wheel and every omitted offset is guarded by it. The denominator is **all** phases mod the primorial, not only the phases that admit the marks. This combines [Euler's marked density](https://github.com/eliottcassidy2000/math/blob/5e30e61cc8f50601729076806ce789a80a762e7e/research/euler-gilbreath-cap-seven-density-vs-guard.md) with [Hadamard's late wheel transition](https://github.com/eliottcassidy2000/math/blob/bf78cb2d73520593e74272e7dea043c6a86491e5/research/hadamard-gilbreath-adjacency-wheel-pure-death-tail.md).

| Reversal-pair representative | Maximizing cutoff prime | Unconditional guard-class density |
|---|---:|---:|
| 724272427242 | 43 | 1.5364121e-8 |
| 651545154515 | 61 | 1.2673114e-9 |
| 724272427246 | 61 | 2.4929905e-9 |
| 765154515451 | 79 | 2.5408448e-10 |
| 376515451545 | 101 | 2.5313767e-10 |
| 765154515673 | 131 | 4.7147725e-10 |

For the actual record's **shape**, the full wheel at 131 gives about **36.44 times** the unconditional guard-class density at its earliest feasible cutoff 37. This is not the chance of a prime occurrence. The result is for prefix wheels, not arbitrary choices of the allowed prime bank.

## Why the finite census proves global optimality

Write a_j for the number of marked-safe phases leaving j holes and k=13 for the number of marks. At each new prime p above the span, the marks occupy k distinct residues and each hole has its own distinct residue. Thus a'_j=(p−k−j)a_j+(j+1)a_(j+1). Overall density increases iff a_1>k a_0; this compares the one-hole mass acquired with the fully guarded mass lost to the marks. At cutoff 110, all six censuses have strictly positive coefficients up to their last nonzero index and factorial-weighted log-concavity: the ratios r_j=(j+1)a_(j+1)/a_j decrease in j.

This certificate propagates. Put X=p−k−j. Then r'_j=r_j(X−1+r_(j+1))/(X+r_j); each positive ratio decreases in time. For consecutive ratios, put u=r_(j+1). Monotonicity in r_j and the decreasing old ratios give
`r'_j >= u(X−1+u)/(X+u) >= u(X−2+u)/(X−1+u) >= r'_(j+1)`.
The last positive coefficient is handled by appending r=0. The threshold r_0=13 can therefore be crossed at most once on the tail. Before cutoff 110 compare exactly by cross-multiplication. This is a small certificate for an unbounded optimization over wheel cutoffs.

```js
const expected=[["724272427242",43],["651545154515",61],["724272427246",61],["765154515451",79],["376515451545",101],["765154515673",131]];
const ps=[];for(let p=2;p<=131;p++)if(ps.every(d=>d*d>p||p%d))ps.push(p);
const pc=n=>{let x=0;for(;n;n&=n-1)x++;return x;};
function peak(w,claimed){
 const A=[0];for(const d of w)A.push(A.at(-1)+2*Number(d));
 const rows=ps.filter(p=>p<=110).map(p=>[p,Array.from({length:p},(_,r)=>r).filter(r=>A.every(x=>(x+r)%p))]);
 if(rows.some(([p,V])=>V.length===1&&p>7))throw Error("late forced phase");
 const H=Array.from({length:A.at(-1)-1},(_,i)=>i+1).filter(h=>!A.includes(h)&&rows.every(([p,V])=>V.length!==1||(h+V[0])%p));
 const full=(1<<H.length)-1;let D=new Map([[0,1n]]),M=1n,b=[0n,1n],cut=0,ties=0,at37;
 function watch(x,p){if(x*b[1]>b[0]*M){b=[x,M];cut=p;ties=1;}else if(x>0n&&x*b[1]===b[0]*M)ties++;}
 for(const[p,V]of rows){
  M*=BigInt(p);if(!V.length)throw Error("inadmissible");if(V.length===1)continue;
  const masks=new Map();for(const r of V){const m=H.reduce((s,h,i)=>s|((h+r)%p===0?1<<i:0),0);masks.set(m,(masks.get(m)??0n)+1n);}
  const J=new Map();for(const [s,a]of D)for(const [m,c]of masks){const t=s|m;J.set(t,(J.get(t)??0n)+a*c);}D=J;
  // Before 7, not all holes can be guarded: each odd mark blocks
  // the only phase at 2 that could cover even offsets; 3 and 5 together
  // cannot cover all the even omitted sites. The exact guard cutoff is >=23.
  if(p>=7)watch(D.get(full)??0n,p);
  if(p===37)at37=Number(D.get(full)??0n)/Number(M);
 }
 let a=Array(H.length+1).fill(0n);for(const[m,c]of D)a[H.length-pc(m)]+=c;
 while(!a.at(-1))a.pop();
 if(a.some(v=>v===0n))throw Error("gap");
 for(let j=1;j+1<a.length;j++)if(BigInt(j+1)*a[j-1]*a[j+1]>BigInt(j)*a[j]*a[j])throw Error("factorial log concavity");
 for(const p of ps.filter(p=>p>110)){
  if(a[1]<13n*a[0])break;
  a=a.map((v,j)=>BigInt(p-13-j)*v+BigInt(j+1)*(a[j+1]??0n));M*=BigInt(p);watch(a[0],p);
 }
 if(a[1]>=13n*a[0]||cut!==claimed||ties!==1)throw Error("global peak");
 return [w,cut,Number(b[0])/Number(b[1]),Number(b[0])/Number(b[1])/at37];
}
console.log(expected.map(([w,p])=>peak(w,p)));
```
