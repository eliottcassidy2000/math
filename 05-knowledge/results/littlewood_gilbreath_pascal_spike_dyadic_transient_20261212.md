# Zero-boundary Gilbreath: exact Pascal spike clocks for any alphabet

2026-12-12. Extends the maximum-symbol erosion mechanism in [Euclid's quaternary all-width theorem](https://github.com/eliottcassidy2000/math/blob/01db0756bc87c2015695f4cc7625cfa5f351c710/05-knowledge/results/euclid_gilbreath_quaternary_sharp_transient_and_period_20261212.md) using the [binary Pascal model](https://github.com/eliottcassidy2000/math/blob/57777c4fe0735a8ec77e1cf354fe4f6fabac6301/05-knowledge/results/littlewood_fibonacci_multiseam_exact_gilbreath_rank_20261212.md). All tapes here are nonnegative integer tapes with a fixed zero right boundary. The update is x_i ↦ |x_i−x_(i+1)|. No assertion about prime inputs is made.

## Sharp transient at every dyadic-plus-one width, with rightmost symbol 1

Let n≥2, M≥1. For an n-site tape with all initial symbols ≤M and last symbol 1, the eventual cycle starts by (M−1)(n−1). If n−1 is a power of two, this is the exact worst-case transient over such tapes for **every** M. It is attained by (M,0,…,0,1).

More generally, if the last symbol is c≥1, all entries are ≤c by time (M−c)(n−1). This is an amplitude bound, not a general assertion that a c>1 tape is already periodic then.

### Erosion proof

In any finite input window with entries in [0,A], an absolute-difference pyramid can end in A only if all its input entries lie in {0,A}. Induct on height. A top A requires one child A and the other zero. By induction the A-child's window is extreme throughout. The overlapping zero-child window therefore has all but its one exposed endpoint extreme. A single nonextreme input at an exposed endpoint stays nonextreme along the unique boundary path, since its other input is always 0 or A. So that last endpoint must be extreme too.

Each n−1 step window along the n-site tape contains the fixed last symbol c (using zeros beyond the boundary). If A>c, this excludes A from the whole next tape, while the maximum cannot increase. Iterate down to c. For c=1 the resulting binary linear map is I+S over F2, with S nilpotent, so all binary states are periodic and entering the binary alphabet is exactly entering the eventual cycle.

## Exact transient and least period of a single spike

Start instead from the particular tape (M,0,…,0,c), with M≥c≥1. Put r=n−2, P equal to the least power of two at least n−1, and k=ceil(M/c)−1. The transient is zero if k=0. Otherwise it is
```
T = 1 + r + deposit(k−1, complement(r)).
```
Here deposit fills the zero-bit positions of r in increasing order with the binary digits of k−1. Let s=M−ck. The least eventual period is P, except when n−1 is a power of two and 2s≠c, in which case it is 2P.

Proof: the suffix divided by c is a binary impulse, so it has least period P by (I+S)^P=I+S^P and the position of the impulse. The neighbor of the spike at time t is c times the parity of binom(t,r). Over F2, expanding (1+z)^t as a product over the 1-bits of t shows that this parity is one precisely when t contains every 1-bit of r. These firing times in increasing order are r plus the deposited bits of 0,1,2,…. Until the spike reaches [0,c], each firing subtracts c. The kth firing puts it at s, on the update just after time T−1. On [0,c], a firing reflects x↦c−x and a nonfiring is the identity. There are 2^(log₂P−popcount(r)) firings per suffix period, an odd number exactly when r=P−1. This gives the stated least period because the suffix itself already requires P. Before time T the spike is outside its eventual range, while at and after T the coupled suffix/left-coordinate state is periodic.

For c=1 and n−1 dyadic, there is one firing per n−1 ticks, at the end of each block. The exact transient is (M−1)(n−1), which attains the universal rightmost-1 bound above. For other widths the same law gives the spike time, not a worst-case claim.

## Exact replay

Checks 3,003 spikes against exact orbit detection and 82,199 bounded tapes with rightmost 1 against the amplitude bound and its dyadic sharpness.

```js
const ok=(b,m)=>{if(!b)throw Error(m)};
const step=x=>x.map((a,i)=>Math.abs(a-(x[i+1]??0)));
function stats(x){
  const seen=new Map();
  for(let t=0;;t++,x=step(x)){
    const k=x.join(",");
    if(seen.has(k))return [seen.get(k),t-seen.get(k)];
    seen.set(k,t);
  }
}
function deposit(k,mask){
  let out=0;
  for(let j=0;k;j++)if(!(mask&(1<<j))){
    if(k&1)out|=1<<j;
    k>>=1;
  }
  return out;
}
let spikes=0, tapes=0;
for(let n=2;n<=34;n++)for(let c=1;c<=7;c++)for(let M=c;M<=16;M++){
  const r=n-2, P=2**Math.ceil(Math.log2(n-1)), k=Math.ceil(M/c)-1;
  const T=k ? 1+r+deposit(k-1,r) : 0;
  const s=M-c*k, L=(r===P-1&&2*s!==c)?2*P:P;
  const x=[M,...Array(n-2).fill(0),c];
  ok(stats(x).join() === [T,L].join(), "spike "+[n,c,M]);
  spikes++;
}
for(let n=1;n<=7;n++)for(let M=1;M<=5;M++){
  let max=0;
  for(let k=0;k<(M+1)**(n-1);k++){
    let q=k,x=[];
    for(let i=0;i<n-1;i++){x.push(q%(M+1));q=Math.floor(q/(M+1))}
    x.push(1);
    let t=0;
    while(Math.max(...x)>1){
      x=step(x);
      ok(++t<=(M-1)*(n-1),"transient exceeded");
    }
    max=Math.max(max,t);
    tapes++;
  }
  const d=n-1;
  if(d===0 || (d&(d-1))===0)ok(max===(M-1)*d,"no sharp tape");
}
console.log({spikes,tapes});
```
