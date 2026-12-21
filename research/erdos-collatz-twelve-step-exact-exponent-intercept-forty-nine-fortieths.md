# The continuous Collatz envelope retains the exact exponent at intercept 49/40

**Proved for the fair parity-tail model, not a claim about an individual orbit.** For the joint envelope W=max((1+1/λ)A,A+B/b), reduce the sufficient height condition to n>λK+49/40 without changing the exact exponential survival rate ρ≈0.965906553 per bit. This strengthens the [eleven-step 5/4 bound](lagrange-collatz-eleven-step-envelope-height-five-fourths.md) for the **continuous scalar envelope**. The [zero-intercept integer-cylinder result](heraclitus-collatz-zero-intercept-cylinder-ballot-prefactor.md) is a separate, more arithmetic test using least representatives.

For the upper bound use the scalar updates W/2 and 3W/2+1/(2b), discarding a word as soon as any prefix is at most 1. Let q=log(log 2 / log(3/2))/log 3 and ρ=((1/2)^q+(3/2)^q)/2. The finite certificate below shows that the expected surviving value of V(W)=W^q−1/2 after 12 fair bits is at most ρ^12 V(W) for every W>1. Since surviving V≥1−1/2, iterating over ⌊t/12⌋ blocks gives the same exponent (the incomplete block only affects the constant). The matching slope lower bound is unchanged: rotate words with ⌈t log₃2⌉ odds after a minimum of the multiplicative walk, so no multiplicative prefix falls below 1. At least 1/t of the binomial family survives, enough for the exponential lower bound. This is a bound on cylinder mass rather than descent of each exceptional seed.

## Why finitely many rational cuts suffice

For any 12-letter word, each affine prefix has positive slope and nonnegative intercept. Its survival condition is W>h, where h is the maximum of 1 and the rational roots at which each prefix reaches 1. On any open interval between such cutoffs, its surviving words are fixed. The derivative of the drift (surviving moment minus ρ^12 V) is at most

```
q W^(q−1) [ Σ_surviving a_word^q / 2^12 − ρ^12 ] ≤ 0.
```

Indeed (aW+d)^(q−1) ≤ (aW)^(q−1) for d≥0 and q<1, and summing a_word^q over all words gives 2^12 ρ^12. Hence it suffices to check the right-hand value at **every** rational cutoff. This is an exact first-hit partition, in the spirit of [the marked Collatz staircase](collatz-joint-envelope-shifted-potential-exact-decay-exponent.md); it does not sample real heights and extrapolate.

The replay uses integer fractions to sort and merge cutoffs. It encloses powers with monotone tables on the mantissa interval [1,2], using interval bounds for both q and ρ. The logarithm uses the positive atanh series with its geometric remainder (ratio at most 1/9); the exponential uses its positive Taylor series with a geometric remainder after term 64. In each case the tail is below one unit at scale 2^56 on the code's input ranges. Fixed-point rounding is directed at every step. A numeric mantissa input has relative error below 10^−13, since integer operands are exact and the positive rational expressions need only a few standard binary64 operations. Taking an extra grid point away from each bound is conservative, also across a power-of-two boundary. All sums of scaled integer bounds fit inside the exact-integer range of binary64; the final comparison uses the lower value of ρ rounded down.

The 1,998 cutoffs all have a verified positive drift margin: ρ^12 V minus the right-hand surviving average is at least 0.000833.

## Exact interval replay

```js
const Q=1n<<56n,U=1<<24,M=16384;
const floor=(a,b)=>a/b, ceil=(a,b)=>(a+b-1n)/b;
function lr(n,d,up){ // ln(n/d), 1 <= n/d <= 2, n,d exact
 let nn=n-d,dd=n+d,p=nn,b=dd,s=0n;for(let j=0n;j<22n;j++){s+=(up?ceil:floor)(2n*Q*p,b*(2n*j+1n));p*=nn*nn;b*=dd*dd;}return s+(up?1n:0n);
}
function ex(t,up){ // 0 <= t/Q <= 10
 if(t>10n*Q||t<0n)throw Error("exp range");
 let term=Q,s=Q;
 for(let j=1n;j<=64n;j++){term=(up?ceil:floor)(term*t,Q*j);s+=term;}
 return s+(up?1n:0n);
}
const l2=[lr(2n,1n,false),lr(2n,1n,true)],l15=[lr(3n,2n,false),lr(3n,2n,true)],l3=[l2[0]+l15[0],l2[1]+l15[1]];
const q=[4880771n,4880772n],D=10000000n;
if(ex(ceil(q[0]*l3[1],D),true)*l15[1]>=Q*l2[0]||
 ex(floor(q[1]*l3[0],D),false)*l15[0]<=Q*l2[1])throw Error("q bracket");
const inv2=floor(Q*Q,ex(ceil(q[1]*l2[1],D),true)),pow15=ex(floor(q[0]*l15[0],D),false);
if((inv2+pow15)*D<=2n*9659065n*Q)throw Error("rho bracket");
const t=[[],[]],kpow=[[],[]];
for(let v of [0,1]){
 const round=v?ceil:floor;
 for(let i=0;i<=M;i++)t[v].push(ex(round(q[v]*lr(BigInt(M+i),BigInt(M),!!v),D),!!v));
 for(let j=0;j<=25;j++)kpow[v].push(ex(round(q[v]*BigInt(j)*l2[v],D),!!v));
}
const F=[[],[]];for(let v of [0,1])for(let j=0;j<=25;j++)F[v].push(t[v].map(x=>Number((v?ceil:floor)(x*kpow[v][j]*BigInt(U),Q*Q))));
function bound(x,up){let k=0;while(x>=2){x/=2;k++}let i=Math.floor((x-1)*M);
 // The passed x approximation is within 1e-13 relative; allow one extra grid step.
 if(up){i+=2;if(i>M)return F[1][k+1][1];return F[1][k][i];}
 i--;if(i<0)return k===0?U:F[0][k-1][M-1];return F[0][k][i];
}
const L=12,N=1<<L,Z=49*N,A=U/2;
let R=[];
function go(j,a,b,h,k){
 if(j===L){R.push([a,b,h,k]);return;}
 for(let [c,d] of [[a,b],[3*a,3*b+20*(1<<(j+1))]]){
  let H=49*(1<<(j+1))-d,K=49*c;
  if(H*k>h*K)go(j+1,c,d,H,K);else go(j+1,c,d,h,k);
 }
}
go(0,1,0,1,1);
R.sort((u,v)=>u[2]*v[3]-v[2]*u[3]);let min=1e20,tests=0;
for(let i=0;i<R.length;){
 let [,,h,k]=R[i],w=h/k,j=i+1;
 while(j<R.length&&R[j][2]*k===h*R[j][3])j++;
 let sum=0;
 for(let l=0;l<j;l++){let [a,b]=R[l];sum+=bound((49*a*w+b)/Z,true)-A;}
 if(!Number.isSafeInteger(sum))throw Error("sum range");
 let lower=Number(BigInt(N)*BigInt(bound(w,false)-A)*9659065n**12n/(10000000n**12n));
 let margin=lower-sum; if(margin<min)min=margin;
 tests++;i=j;
}

if(tests!==1998||min<57245904)throw Error("failed");
console.log({tests,min,scaledMargin:min/N/U});
```
