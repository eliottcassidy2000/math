# The full reflection clock forces one actual A203069 successor at all but 36 centers

**PROVED for the marked nested flags, not unrestricted repair.** In [Hardy's flag](https://github.com/eliottcassidy2000/math/blob/a45cdcf9ca21076a76ae2b9d9418200382384470/research/hardy_a203069_one_board_nested_seam_flags_20261213.md), let H=2^h≥32, M=2^b, and q=HM. The full clock means H≡2 modulo every odd prime below 4M. This improves [Fermat's order bound](https://github.com/eliottcassidy2000/math/blob/2cae05a5c636d11fa0562a6469981149c230eeba/research/fermat_a203069_hardy_flag_actual_step_lower_bound_20261213.md) for this same clock. As there, use the established A203069 positional displacement 8 and jump bound 11. Count consecutive transitions of the full sequence with both labels in [1,q], not newly adjacent labels of a clipped order.

Put A_0=0 and let A_r count actual captured successors by rank r. The reference increment is B_r=M/2^(r−1), including B_1=M. Then:
- `sum_r |A_r−A_(r−1)−B_r| ≤ 180`, uniformly in q and the height of the flag.
- More precisely, at each rank r≥6 the increment equals B_r **exactly**.
- Thus the largest rank captures 2M−1+O(1) actual successors rather than just Θ(M). At most 36 centers can lose their central transition, or gain noncentral ones.

The 64-row minimum remains 224. The result does not assert that arbitrary perfect masks have comparable coverage.

## A full natural-order collar

Write a(i) for the sequence. Suppose m≥30 and all odd integers 2m+z with −45≤z≤27 are composite. At position i in [m−14,m+6], the previous label lies in [i−9,i+7]. The earliest unused label of the required parity lies in [i−8,i+8]: smaller labels have appeared by the displacement bound, and the actual choice is at most i+8. Its sum with the previous label belongs to the stipulated composite interval, so it is chosen, with no skipped labels. The whole range of positions therefore takes labels in increasing order *within each parity*. All labels used before position m−14 are at most m−7. For each position i in [m−5,m+6] the pre-used labels are all smaller than i, with one for each earlier position of the same parity before the reset. The increasing choices from the remaining labels must therefore give a(i)=i. This is a twelve-label version of the two-label reset.

## The existing clock transfers the whole collar

Every short reflected pair is symmetric about exactly one of the centers m|m+1, where m=Hw/2, 1≤w≤2M−1. Its two labels sum to Hw+1; its first rank is 1+v₂(w), as in [the valuation dictionary](https://github.com/eliottcassidy2000/translations/blob/b9dbffe7bfec3d44371d8f5489fbf354bc187875/greedy-integer-permutations/reflection-flag-successors-by-sum-valuation.md). There are exactly six candidate unordered pairs per center, with gaps 1,3,5,7,9,11, hence endpoints in [m−5,m+6]. The 2M−1 centers partition into B_r centers at each first rank.

For **every** interior w with 24≤w≤2M−14 and each odd z in the collar, the smaller odd integer 2w+z is in [3,4M−1]. Take *any* prime dividing it. The full clock makes that prime divide Hw+z, and Hw+z>2w+z, so it is a proper divisor. No CRT selection of center residues is needed. The reset makes every label at the center collar sit in its natural position. Of the six candidates, precisely the central edge m,m+1 is then an actual successor. At most 23 small and 13 large centers escape this proof, and each can cause errors from −1 to +5. Bound their total absolute contribution by 36·5. At rank r≥6 every w of valuation r−1 lies at least 32 from both ends 0 and 2M, so the collar proof covers it even if that rank contains only one center.

The reuse of [the old stopped-ROOT frontier](https://github.com/eliottcassidy2000/math/blob/211c26fe3126bd697991ccce8e493ba123d4ca80/05-knowledge/results/root_frontier_penrose_20261017.md#L32-L74) is methodological: stop at a finite interface rather than assume global monotone dynamics. Here displacement provides the interface and a fixed translated divisor bank controls it. This does not transfer Collatz dynamics into A203069.

## If the full clock is not imposed

The same collar gives an unconditional asymptotic with a larger error on **every** reflected board H≥32, whether perfect or not. At rank r the B_r centers form an arithmetic progression. For any collar z the tests Hw+z along it form a progression with power-of-two modulus and odd residue. In [Montgomery–Vaughan's interval Brun–Titchmarsh theorem](https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf), take interval length equal to that modulus times B_r. Its log ratio is log B_r and the modulus-to-totient ratio is 2. Thus the number of prime tests for this offset is O(B_r/log(2B_r)), uniformly in H and r (bounded B_r are trivial). The 37 offsets and at most two initial centers give the same exceptional-center scale. This proves A_r−A_(r−1)=B_r+O(B_r/log(2B_r)) without a clock; it does not certify every repair sum composite without a clock.

## Replay

Checks 132 actual twelve-label reset windows in a 300,000-term literal greedy prefix and 140,970 modular collar taps at 3,810 interior flag centers. The very large clocked boards are checked by modular arithmetic, not generated as permutations.

```js
const N=300000, P=new Uint8Array(2*N+100).fill(1); P[0]=P[1]=0;
for(let p=2;p*p<P.length;p++)if(P[p])for(let i=p*p;i<P.length;i+=p)P[i]=0;
const a=new Int32Array(N+1),seen=new Uint8Array(N+50),head=[2,1];
seen[1]=1;a[1]=1;head[1]=3;
for(let i=2;i<=N;i++){
 let t=head[i&1];
 while(seen[t]||P[t+a[i-1]])t+=2;
 if(Math.abs(t-i)>8||Math.abs(t-a[i-1])>11)throw Error('inherited bounds');
 seen[t]=1;a[i]=t;while(seen[head[i&1]])head[i&1]+=2;
}
let windows=0;
for(let m=30;m<=N-10;m++){
 let yes=true;for(let z=-45;z<=27;z+=2)if(P[2*m+z]){yes=false;break;}
 if(!yes)continue;
 windows++;
 for(let i=m-5;i<=m+6;i++)if(a[i]!==i)throw Error('reset');
}
function fac(x){for(let p=3;p*p<=x;p+=2)if(x%p===0)return p;return x}
function ord(p){let y=2,k=1n;while(y!==1){y=2*y%p;k++;}return k;}
const gcd=(a,b)=>b?gcd(b,a%b):a;
function pow(h,p){let t=2n,x=1n,pb=BigInt(p);for(;h;h>>=1n,t=t*t%pb)if(h&1n)x=x*t%pb;return Number(x);}
let taps=0,centers=0;
for(let b=5;b<=10;b++){
 const M=2**b,X=4*M,res={},pows={};let D=1n;
 for(let p=3;p<X;p+=2)if(fac(p)===p){const k=ord(p);D=D/gcd(D,k)*k;}
 for(let w=24;w<=2*M-14;w++){
  centers++;
  for(let z=-45;z<=27;z+=2){const x=2*w+z;
   if(!(x>1&&x<X))throw Error('out of range');
   const p=res[x]??(res[x]=fac(x)),Q=pows[p]??(pows[p]=pow(D+1n,p));
   if((Q*w+z)%p)throw Error('lost divisor');
   taps++;
  }
 }
}
console.log({windows,centers,taps});
```
