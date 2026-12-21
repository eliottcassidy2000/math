# Four shores: collisions of labels and the five-prime wheel cutoff

This extends [the three-shore CRT permutation cap](https://github.com/eliottcassidy2000/math/blob/d77080ae4378a206db0332c57b1ca4a974307147/research/hadamard-gilbreath-three-shore-wheel-crt-permutation-cap.md) to A={0,1,2,3}, integer unit slope s≥4, with active wheel primes (none dividing s) and all observed primes above them. The affine half-offset is s i+a_i. A literal binary third row is computed from the consecutive increasing half-offsets.

Let M be the wheel product. The number of completely blocked residues, before translating and dilating by the phase and unit slope, is exactly

    sum over B⊆A of (−1)^|B| product over wheel primes p of (p−|B mod p|).

For a subset B, the product counts positions where every label in B survives. Inclusion-exclusion then counts positions where no label survives. The actual blocked CRT points, not just their number, control width: it is the largest circular gap between them minus one. With 3,5,7 the only unscaled blocked points are 48 and 54: 3 blocks both 0 and 3 at once, and the other primes split 1 and 2. Because their separation is a nonzero multiple of 3 at every unit slope and can attain ±3, the raw cap is 105−3−1=101.

| Active primes | Blocked positions per period | Exact raw width | Exact width with nonzero literal binary third row | Maximizing binary slopes modulo wheel product |
|---|---:|---:|---:|---|
| 3,5,7 | 2 | 101 | 98 | 34, 71 |
| 3,5,7,11 | 52 | 101 | 98 | 34, 1121 |
| 3,5,7,11,13 | 1090 | 101 | 84 | 2047, 3412, 11603, 12968 |

Adding 13 leaves the unrestricted cap unchanged, but reduces the best binary tape from 98 to 84. At slope 2047 and starting wheel index 8834, an extremal 84-label tape is

    310010213311223320010213311220021223320011223310010213311220011323310011220011223310

Here the index shift implements a choice of starting phase. The transfer retains the last three labels and whether a 1 has already occurred in the literal third row. Appending d to a,b,c is valid iff abs(abs(d-2c+b)-abs(c-2b+a))≤1. The raw run length computed at each starting index is an upper bound on any continuation, so it allows pruning without discarding a maximizer. All maximizing witnesses were checked directly against the wheel and the third-row formula.

These are unconditional exclusions under the stated affine, unit-scale, active-prime conditions, with sharpness in the wheel model. Dickson would supply actual consecutive-prime extremizers: keep the displayed slopes modulo active primes, make the slope divisible by the other primes up to the tape length, and give each skipped odd offset a distinct prime guard larger than the full span. The selected forms remain admissible. No prime-2 leading-wall result follows.

## Exact replay

```js
const run=(P,k)=>{const gcd=(a,b)=>b?gcd(b,a%b):a,H=Math.abs,M=P.reduce((a,b)=>a*b,1),K=k**3,F=k*k;
let raw=0,binary=0,rs=[],bs=[],w,dead=[],labels=Array.from({length:k},(_,i)=>i);
for(let i=0;i<M;i++)if(labels.every(a=>P.some(p=>(i+a)%p===0)))dead.push(i);
const allow=Array.from({length:M},(_,i)=>labels.filter(a=>P.every(p=>(i+a)%p)));
for(let s=1;s<M;s++)if(gcd(s,M)===1){const A=Array.from({length:M},(_,i)=>allow[s*i%M]);let rr=0,bb=0,bw,j=0;
const lens=new Int16Array(2*M+1);for(let x=2*M-1;x>=0;x--)lens[x]=A[x%M].length?lens[x+1]+1:0;
for(let st=0;st<M;st++){let n=lens[st];rr=Math.max(rr,n);if(n<=Math.max(bb,binary-1))continue;let D=new Map([[0,""]]);for(let i=0;i<n;i++){let E=new Map;for(let [v,t] of D)for(let d of A[(st+i)%M]){let j=v%K,c=j%k,b=(j/k|0)%k,a=j/F|0;let z=i<3?0:H(H(d-2*c+b)-H(c-2*b+a));if(z<=1){let key=k*(j%F)+d+(v>=K||z===1?K:0);if(!E.has(key))E.set(key,t+d);}}if(!E.size)break;D=E;if(i+1>bb){let c=[...E].find(([q])=>q>=K);if(c){bb=i+1;bw=[s,st,c[1]];}}}}
if(rr>raw){raw=rr;rs=[];}if(rr===raw)rs.push(s);
if(bb>binary){binary=bb;bs=[];w=bw;}if(bb===binary)bs.push(s);}
return {P,k,M,raw,binary,rs,bs,w,dead};};
for(const P of [[3,5,7],[3,5,7,11],[3,5,7,11,13]]){
 const {raw,binary,bs,dead}=run(P,4);
 console.log(P,raw,binary,bs,dead.length);
}
```
