# A prime-wheel ranking that reverses at 1427

In the four-exception full-gap alphabet {6,12}, the [four admissible thirteen-site shapes](https://github.com/eliottcassidy2000/math/blob/96f29e72e24b3469c735800d1d004f4a76842dce/research/fermat-gilbreath-thirteen-site-exclusion-through-twenty-trillion.md) all span 96, in reflection pairs (282,1416) and (564,708). Here a wheel phase is sampled uniformly among residues avoiding every marked zero class. An unmarked even site is **guarded** when at least one wheel prime divides its shifted value. There are 36 such sites; odd offsets are already composite for odd starts above the wheel. This is a finite conditional wheel model, not a conditional distribution of actual prime tuples.

**Cutoff and crossover.** The least prime cutoff at which all 36 sites can be guarded is 43 for each shape. At cutoff 43 the middle pair's complete-guard fraction is 5386/11147673600 versus 2205/8360755200 for the outer pair. The middle pair stays ahead at every prime cutoff through 1423, but the outer pair takes over at **1427**, forever. In fact by 1427 its deficit is stochastically smaller at *every* threshold. Larger wheels do not preserve the ordering of the earliest feasible wheel.

## Exact recurrence

Through 47, a bitmask of unguarded sites is enough. At a prime p, every admissible phase removes the subset of holes in its zero residue class; multiply integer multiplicities of independent choices and aggregate by remaining mask. Reflection preserves the histogram by r↦−r−96.

At each prime p≥53, the thirteen marks occupy distinct residues and so do all 36 even holes, with no overlap between those two sets. Indeed any difference of two offsets is even and at most 96, below 2p. Thus a phase among p−13 choices kills each particular unguarded hole with probability 1/(p−13), and can't kill more than one. With deficit K and cumulative F(k)=Pr(K≤k),
```text
F_new(k) = (1−(k+1)/(p−13)) F(k) + ((k+1)/(p−13)) F(k+1).
```
On the reachable deficits all coefficients are nonnegative. A pointwise sign for the difference of two cumulative distributions is therefore permanent. Exact sign changes for middle minus outer, indexed at deficits 0 through 10:
```text
47  +++++-----0
61  ++++------0
103  +++-------0
193  ++--------0
449  +---------0
1427  ----------0
```
The intermediate sign changes matter: knowing only the earliest full cover, or only the average deficit, misses when the ordering actually flips.

## Exact replay

```js
const T=[[0,6,18,24,36,48,54,60,66,78,84,90,96],[0,6,12,24,30,42,54,60,66,72,84,90,96],[0,6,12,24,30,36,42,54,66,72,84,90,96],[0,6,12,18,30,36,42,48,60,72,78,90,96]];
const primes=[];
for(let p=2;p<=1427;p++) if(primes.every(q=>q*q>p || p%q)) primes.push(p);
function hist(L,z){
  const H=Array.from({length:47},(_,i)=>2+2*i).filter(x=>!L.includes(x));
  let C=new Map([[(1n<<BigInt(H.length))-1n,1n]]);
  for(const p of primes.filter(p=>p<=z)){
    const D=new Map;
    for(let r=0;r<p;r++) {
      if(L.some(x=>(r+x)%p===0)) continue;
      let m=0n;H.forEach((x,i)=>{if((x+r)%p===0)m|=1n<<BigInt(i);});
      D.set(m,(D.get(m)||0n)+1n);
    }
    const N=new Map;for(const [m,a] of C)for(const [b,n] of D){
      const u=m&~b;N.set(u,(N.get(u)||0n)+a*n);
    }C=N;
  }
  const d=Array(37).fill(0n);
  for(let [m,n] of C){let k=0;for(;m;m&=m-1n)k++;d[k]+=n;}
  return d;
}
for(const T0 of T){
  if(hist(T0,41)[0]!==0n || hist(T0,43)[0]===0n)throw Error("cutoff");
}
const [a,b]=T.slice(0,2).map(t=>hist(t,47));
const sum=x=>x.reduce((a,b)=>a+b,0n);
let D=a.slice(0,11).map((x,k)=>b[k]*sum(a)-x*sum(b));
function signs(){
  let s=0n;return D.map(x=>{s+=x;return s>0n?"+":s<0n?"-":"0";}).join("");
}
let prev=signs(), changes=[[47,prev]];
for(const p of primes.filter(p=>p>=53)){
  D=D.map((x,k)=>BigInt(p-13-k)*x+BigInt(k+1)*(D[k+1]||0n));
  const z=signs();if(z!==prev){changes.push([p,z]);prev=z;}
}
if(JSON.stringify(changes)!=="[[47,\"+++++-----0\"],[61,\"++++------0\"],[103,\"+++-------0\"],[193,\"++--------0\"],[449,\"+---------0\"],[1427,\"----------0\"]]")throw Error(JSON.stringify(changes));
```
