# The cap-three density value dimension is between 0.90513965 and 0.90513970

The [value law and entropy interpretation](https://github.com/eliottcassidy2000/math/blob/859d74b7842ef869aacd05661abbf803078ba28e/research/cauchy-gilbreath-cap-three-density-value-entropy-bounds.md) use R=Σ_(j≥0) 2^(−j)G_j, with independent P(G_j=k)=(2/3)3^(−k). The fractional part is stationary and ergodic under doubling, because doubling discards the first independent geometric digit modulo 1. Its dyadic dimension is the binary entropy rate h. The following finite sandwich proves the stated bracket.

## Two finite conditional entropies pin the rate

Let A_n=Σ_(j=1)^n 2^(n−j)G_j modulo 2^n, and let C=floor(R) be an independent carry. The actual stationary block distribution is B_n=A_n+C modulo 2^n: multiply a fractional output by 2^n, and split off the fresh geometric tail. Hence H(A_n)≤H(B_n)≤H(A_n)+H(C), by mixture concavity and the entropy chain rule. In particular their rates agree.

Let h_n=H(A_n)−H(A_(n−1)). This equals the conditional entropy of the leading bit of A_n given all its lower bits. Appending a fresh G makes the low bit its parity, independent of K=floor(G/2), where K has geometric ratio 1/9. The rest is A_n+K modulo 2^n. Conditional entropy of the leading bit given lower bits is invariant under each cyclic translate (a permutation of the low bits and an optional bit flip for each low word). It is concave in the joint distribution, so averaging the translates cannot lower it. This gives h_(n+1)≥h_n, and equality of the rates shows h_n≤h. On the stationary side, H(B_n)−H(B_(n−1))≥h by stationarity. Thus the two computed *differences*, rather than averages of n bits, give rigorous lower and upper bounds.

## Carry truncation and arithmetic error

The carry map C↦floor((G+C)/2) is stationary on floor(R). Under identical G, two input integers at distance d have expected next distance at most 3d/4: for even d it is d/2; for odd d the discrepancy above d/2 is at most 1/4, since G has parity probabilities 3/4 and 1/4. Starting from 0, after m steps the chance of disagreeing with a coupled stationary carry is at most (3/4)^m E(C)≤(3/4)^m. The moment bound E(2^R)≤4 follows by convexity of the log moment on each scaled geometric digit and E(2^G)=2. Clipping all carries to B therefore adds at most 4m·2^(−B) to the coupling error, by monotonicity and a union bound. With m=140,B=64 the combined TV error is below 4e−17. The entropy perturbation is bounded by the binary entropy of this error plus n times the error, by coupling the two symbols.

The replay below uses fixed point scale 2^90. Each of the 140 carry transitions and each finite residue convolution is an ℓ¹ contraction before rounding. Counting at most three rounding units per carry multiplication and a geometric rounding sum for the scalar 1/9 recurrence gives total ℓ¹ arithmetic error below 2^23/2^90. The 100 warm-up scalar updates reduce dependence on a prior cyclic state by 9^(−100). Logarithms use 44 terms of the atanh series after power-of-two normalization, where the series parameter is at most 1/3. The ignored tail is below 3^(−88), and propagation of arithmetic rounding in the scalar logarithm is below 10^4/2^90. Together the induced errors in each displayed entropy difference are less than 1e−10. At n=13 the differences are 0.9051396521534634 and 0.9051396979024319, giving the stated bracket.

This measures the dimension of density *values*, not of the address distribution or of consecutive primes.

```js
const S=1n<<90n, B=64, m=140;
const pow3=Array.from({length:2*B+2},(_,i)=>3n**BigInt(i));
let C=Array(B+1).fill(0n);C[0]=S;
for(let t=0;t<m;t++){
 const D=Array(B+1).fill(0n);
 for(let v=0;v<=B;v++){
  for(let j=v>>1;j<B;j++){
   const l=Math.max(0,2*j-v),u=2*j+2-v;
   D[j]+=C[v]*(S/pow3[l]-S/pow3[u])/S;
  }
  D[B]+=C[v]*(S/pow3[Math.max(0,2*B-v)])/S;
 }
 C=D;
}
function L(x){const z=(x-S)*S/(x+S),zz=z*z/S;let a=z,b=0n;
 for(let j=0;j<44;j++){b+=a/BigInt(2*j+1);a=a*zz/S;}
 return 2n*b;
}
const L2=L(2n*S);
function H(F){let h=0n;
 for(const p of F)if(p){let x=p,k=0n;while(x<S){x*=2n;k++;}
 h+=p*(k*S-L(x)*S/L2)/S;}
 return h;
}
let F=[S],r=[];
for(let n=1;n<=13;n++){
 const N=F.length,D=Array(2*N);let x=0n;
 for(let i=-100;i<N;i++){const j=i&(N-1);x=(x+8n*F[j])/9n;
  if(i>=0){D[2*i]=3n*x/4n;D[2*i+1]=x/4n;}
 }
 F=D;
 if(n>=12){const G=F.map((_,i)=>C.reduce((a,c,j)=>a+c*F[(i-j)&(F.length-1)]/S,0n));r.push([H(F),H(G)]);}
}
console.log(r.map(row=>row.map(x=>Number(x)/Number(S))));
console.log(r[1].map((x,j)=>Number(x-r[0][j])/Number(S)));
```
