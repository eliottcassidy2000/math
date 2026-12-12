# Exact Collatz cancellation fibers with four or five zeros

**Result.** With a odd steps and four zero steps, the largest equal-carry fiber has size four. For a≥2 the numbers of doubletons, tripletons, and quadrupletons are
    binom(a+1,3)−a+3,   binom(a+1,2)−1,   a−1.
Every collision changes only the bottom **three** source bits, for every common suffix. With five zero steps, there are fibers of size five, none larger, and their complete counts are below. The corresponding sharp damage bounds for five and six zero steps are the bottom five and seven bits.

This extends [Nemenyi's two- and three-zero fiber classification](https://github.com/eliottcassidy2000/math/commit/8facfcaa88c94e419254dbfb928918cc853f3975) and supplies a finite transfer method for arbitrary fixed zero count. The high-bit examples at five and six zeros match [Nemenyi's constructions](https://github.com/eliottcassidy2000/math/commit/6be72e9f9061a76b232f96188a6a481c5f2fc9f2), while the upper bounds here are for all odd counts.

## Counts with five zeros

The numbers f_j of fibers of size j≥2 for five zeros and a≥4 are, with x=a−4,
    f₂=7+14x+14 binom(x,2)+6 binom(x,3)+binom(x,4),
    f₃=binom(a+2,3)−a−3,  f₄=binom(a,2)+1,  f₅=3a−5.
The non-singleton counts at a=1,2,3 are respectively (0,2,0,0), (1,2,2,1), (3,4,4,4), in order f₂,…,f₅. In the four-zero case a=1 has one doubleton and one tripleton. For either zero count, a=0 has one singleton; in every case singletons are the total word count binom(a+b,b) minus Σ_(j≥2) j f_j.

## Reverse ternary carry transfer

In the x+1 coordinate, put j_i equal to the number of odd steps before zero i, and let
    S = Σ_(i=0)^(b−1) 2^i (2/3)^j_i,   0≤j₀≤⋯≤j_(b−1)≤a.
As in Nemenyi's identity, source values with a common suffix differ by minus the difference of S. Equal terminal carries are equivalent to equality of S modulo ordinary integers: the canonical carries lie between 0 and 3^a−1, so a multiple of 3^a in their difference forces equality.

To count the m-th moment of fiber size, compare m ordered routes. Process the indices j=a,a−1,…,1. In a route with r zero weights remaining, assign its largest r−s remaining weights to index j, adding 2^r−2^s. If the accumulated coefficients in the m routes do not agree modulo 3, reject; otherwise transport their relative differences to the next index by multiplying by 2/3. Subtracting the common minimum keeps the relative state integral and does not affect the next equality test. This is exactly long division of the S differences from the highest power of 2/3. At j=0 all remaining weights are assigned and there is no test. Sorting the (remaining-count, relative-carry) pairs gives a canonical state; the transition keeps the multiplicity of all choices on the indexed routes, even when their states coincide.

The state space is finite for fixed b and m: new relative spread is at most 2/3 times old spread plus 2(2^b−1)/3. Every nonempty assignment reduces the total zero count left. A no-assignment step either fails divisibility or reduces positive spread; if the spread is zero, it is a single self-loop. Consequently there are no nontrivial directed cycles. If the longest non-loop path has length H, the moment generating series is a sum of terms z^t/(1−z)^u with t≤H and u≤H+1: delete self-loops and allow an arbitrary number at each eligible visited state. Multiplying by (1−z)^(H+1) leaves a polynomial of degree at most 2H+1. Thus comparing a finite list of coefficients against a proposed polynomial tail plus its stated initial exceptions is an identity certificate, not an extrapolation.

For b=4 and m=2,…,5 the numbers of states are 17,36,63,99, with H=4 throughout. For b=5 and m=2,…,6 they are 37,105,227,423,716, with H=6. The replay certifies all the moments listed above. The first moment is the word count. The vanishing of Σ (fiber size)_(b+1), obtained from these moments using falling factorials, excludes any fiber larger than b because each summand is nonnegative. The remaining factorial moments recover the counts uniquely by back substitution.

## Bounding which binary bits can change

For the two-route transfer, all powers j≥w vanish from S modulo 2^w. Their contribution to the *ordinary signed displacement* need not vanish, but is already captured by the relative carry after index w. Enumerate all reachable such states, then complete the final w indices while also recording the two source residues modulo 2^w (each is −1−S modulo 2^w when the word is at least w steps). At index zero the ordinary displacement is the negative of the remaining total S difference. It preserves the upper binary block exactly if adding that signed displacement to the first low residue gives the second low residue as an ordinary integer, without wrapping. The replay checks this for (b,w)=(4,3),(5,5),(6,7), in 111, 1,100, and 9,749 low-state continuations respectively. Shorter words are included by starting in the initial state with fewer indices. At four zeros the residues 16 and 20 both reach 2 in five shortcut steps and differ at bit 2. At five and six zeros Nemenyi's explicit pairs attain bits 4 and 6 respectively. This tests actual bit positions, not only the magnitude of the displacement.

Nothing here estimates which positive integers eventually converge under Collatz.

```js
function comp(b,m){
 const start=Array.from({length:m},()=>[b,0]),key=A=>A.map(x=>x.join(",")).join(";");
 const G=new Map(),Q=[start];G.set(key(start),{A:start});
 for(let p=0;p<Q.length;p++){
  const A=Q[p],W=new Map(),Z=[];
  function go(i,rem){
   if(i===m){
    const min=Math.min(...Z.map(x=>x[1]));const B=Z.map(([r,u])=>[r,(u-min)*2/3]).sort((x,y)=>x[0]-y[0]||x[1]-y[1]);const k=key(B);
    W.set(k,(W.get(k)||0)+1);if(!G.has(k)){G.set(k,{A:B});Q.push(B);}
    return;
   }
   const [r,w]=A[i];for(let s=0;s<=r;s++){
    const u=w+(1<<r)-(1<<s),t=u%3;
    if(i&&t!==rem)continue;
    Z.push([s,u]);go(i+1,t);Z.pop();
   }
  }
  go(0,0);G.get(key(A)).W=W;
 }
 return {G,key0:key(start)};
}

function predicted(a){
 if(a===0)return [0n,1n,0n,0n,0n];
 const n=BigInt(a),N=(n+1n)*(n+2n)*(n+3n)*(n+4n)/24n;
 const b2=a===1?1n:(n+1n)*n*(n-1n)/6n-n+3n;
 const b3=a===1?1n:(n+1n)*n/2n-1n,b4=n-1n;
 return [0n,N-2n*b2-3n*b3-4n*b4,b2,b3,b4];
}

function predict5(a){
 if(a===0)return [0n,1n,0n,0n,0n,0n];
 if(a===1)return [0n,0n,0n,2n,0n,0n];
 if(a===2)return [0n,0n,1n,2n,2n,1n];
 const n=BigInt(a),x=n-4n,N=(n+1n)*(n+2n)*(n+3n)*(n+4n)*(n+5n)/120n;
 const d=a===3?3n:7n+14n*x+7n*x*(x-1n)+x*(x-1n)*(x-2n)+x*(x-1n)*(x-2n)*(x-3n)/24n;
 const e=n*(n+1n)*(n+2n)/6n-n-3n,f=n*(n-1n)/2n+1n,g=3n*n-5n;
 return [0n,N-2n*d-3n*e-4n*f-5n*g,d,e,f,g];
}
const report=[];
for(const b of [4,5])for(let m=2;m<=b+1;m++){
 const {G,key0}=comp(b,m),H=new Map(),busy=new Set();
 function depth(k){
  if(H.has(k))return H.get(k);if(busy.has(k))throw Error("cycle");busy.add(k);
  const v=Math.max(0,...[...G.get(k).W.keys()].filter(j=>j!==k).map(j=>1+depth(j)));busy.delete(k);H.set(k,v);return v;
 }
 const h=depth(key0),bound=Math.max(2*h+1,h+b+2);
 let V=new Map([...G].map(([k])=>[k,1n]));
 for(let a=0;a<=bound;a++){
  const P=(b===4?predicted(a):predict5(a)).reduce((s,c,j)=>s+c*BigInt(j)**BigInt(m),0n);
  if(V.get(key0)!==P)throw Error(JSON.stringify({a,m}));
  V=new Map([...G].map(([k,v])=>[k,[...v.W].reduce((s,[j,n])=>s+BigInt(n)*V.get(j),0n)]));
 }
 report.push({b,m,states:G.size,h,checked:bound+1});
}
function pairbits(b,w){
 const {G,key0}=comp(b,2),M=1<<w,m8=x=>(x%M+M)%M;let checked=0;
 function low(A,j,r0,r1){
  const [[a,x],[b,y]]=A;
  if(!j){
   const u=(1<<a)-1,v=(1<<b)-1;
   const n0=m8(r0-u),n1=m8(r1-v),delta=x+u-y-v;
   if(n0+delta!==n1)throw Error("changed an upper bit");
   checked++;return;
  }
  for(let s=0;s<=a;s++)for(let t=0;t<=b;t++){
   const u=(1<<a)-(1<<s),v=(1<<b)-(1<<t),z=x+u,w=y+v;
   if((z-w)%3)continue;
   const g=Math.min(z,w),Q=Array.from({length:M},(_,i)=>i).find(d=>((d*3**j-2**j)%M)===0);
   low([[s,(z-g)*2/3],[t,(w-g)*2/3]],j-1,m8(r0-Q*u),m8(r1-Q*v));
  }
 }
 for(const v of G.values())low(v.A,w-1,M-1,M-1);
 for(let j=0;j<w-1;j++)low(G.get(key0).A,j,M-1,M-1);
 return checked;
}
console.log(report,pairbits(4,3),pairbits(5,5),pairbits(6,7));
```
