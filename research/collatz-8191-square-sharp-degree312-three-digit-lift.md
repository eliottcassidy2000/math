# The sharp mod-8191² three-digit lift has degree 312

[The normalized five-value trace lift](https://github.com/eliottcassidy2000/math/blob/e1b6da93e45e34fb4214fe61109d72dc256b7dd7/research/ramanujan-collatz-8191-square-sharp-trace-lift-degree-351.md) has degree 351 when it preserves the original trace values. For *three constant outputs, one per chord digit, distinct modulo 8191*, the sharp degree is **312**. One choice of outputs for c/5 mod 25 = 4, 9, 19 is **6909, 170, 0**. Prescribing the actual output values 4, 9, 19 still costs **351**, as does a nonconstant Boolean labeling mod 8191.

Use the ordinary seed coordinate n, an invertible affine change of the cited trace paper's s. Its 195-point board S has every p² lift on the marked rays with the same label, for p=8191. Let M(n)=∏_(x∈S)(n−x). For any assignment let F₀ be its degree-<195 interpolant mod p. The reduction of any polynomial lift is F₀+MH. Taylor expansion forces derivative zero on S, so H on S is −F₀'/M'. Interpolating its unique degree-<195 representative gives the least possible degree 195+deg H when H is nonzero. Conversely, lift F₀+MH coefficientwise, then add p times a degree-≤194 polynomial interpolating the divided value discrepancies at the 195 integer representatives. This fixes the values without changing the large degree.

Let H₄,H₉,H₁₉ be the corrections for the indicators of the three values. Their sum is zero because their assignments sum to a constant. Exact interpolation gives
```
                               H₄     H₉    H₁₉
degree                        156    156    156
coefficient at n^156         8021   6909   1452
degree(6909 H₄ − 8021 H₉)     117
coefficient at n^117         2283
```
Modulo constant assignments there are two dimensions. The correction has degree 156 off the one cancellation line, and degree 117 on its nonzero part. The displayed labels are distinct, attaining the bound. Each nonconstant Boolean assignment is an indicator or complement. The actual labels 4,9,19 have correction coefficient 7179 at degree 156.

The distinctness mod p requirement is essential: if labels may differ only modulo p², multiplying the [degree-117 mod-p compressor](https://github.com/eliottcassidy2000/math/blob/2c650f5d63e6ebf1b3174cb9bed6249c05fe4fa0/research/collatz-8191-sharp-polynomial-degree-three-digit-quotient.md) by p supplies a cheaper encoding. Neither lift reads a finer five-adic exponent phase.

## Replay

Construct `map` as in the [marked 29-ray projection](https://github.com/eliottcassidy2000/math/blob/29f501f67277eb6811709dfa0b62763a24e7da7a/research/collatz-genuine-29-next-five-adic-digit-seed-projection-and-character-limit.md), retaining the 195 entries just before character scans. Its keys are seed residues and values 0,1,3 encode c/5 mod 25 = 4,9,19. Then run:

```js
const raw=[...map];
{
const p=8191, mod=x=>(x%p+p)%p;
const inv=new Int32Array(p);inv[1]=1;for(let i=2;i<p;i++)inv[i]=mod(-(Math.floor(p/i))*inv[p%i]);
let M=[1];
for(const [x] of raw){let Q=Array(M.length+1).fill(0);for(let i=0;i<M.length;i++){Q[i]=mod(Q[i]-x*M[i]);Q[i+1]=mod(Q[i+1]+M[i]);}M=Q;}
const D=M.slice(1).map((a,i)=>mod(a*(i+1)));
const ev=(F,x)=>F.reduceRight((s,a)=>mod(s*x+a),0);
const Bs=raw.map(([x])=>{
 const b=Array(195).fill(0);b[194]=1;
 for(let j=193;j>=0;j--)b[j]=mod(M[j+1]+x*b[j+1]);
 const v=inv[ev(D,x)];if(!v)throw Error("derivative");
 return b.map(y=>mod(y*v));
});
function interpolate(v){const F=Array(195).fill(0);for(let i=0;i<195;i++)for(let j=0;j<195;j++)F[j]=mod(F[j]+v[i]*Bs[i][j]);return F;}
function HH(ls){const F=interpolate(raw.map(([,d])=>ls[d]??0)),df=F.slice(1).map((a,i)=>mod(a*(i+1)));
 const H=interpolate(raw.map(([x])=>mod(-ev(df,x)*inv[ev(D,x)])));
 return [F,H];
}
const H4=HH([1,0,0,0])[1],H9=HH([0,1,0,0])[1],H19=HH([0,0,0,1])[1];
const w=H4.map((x,i)=>mod(6909*x-8021*H9[i]));
if([H4[156],H9[156],H19[156]].join()!=="8021,6909,1452"||
 [H4,H9,H19].some(H=>H.findLastIndex(Boolean)!==156)||
 w.findLastIndex(Boolean)!==117||w[117]!==2283||
 HH([4,9,0,19])[1][156]!==7179)throw Error("correction degrees");
}
```
