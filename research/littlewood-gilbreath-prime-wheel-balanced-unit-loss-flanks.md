# Exact prime-admissible balanced endpoint scores through the common-gap join

In a positive integer half-gap cone capped by H, require depth-n apex H-2 and measure the smaller endpoint distance to {0,H}. Subtract one from every base entry: the cap becomes M=H-1 and the apex is M-1, so this is the unit-loss problem of [Neményi's independent flanks](https://github.com/eliottcassidy2000/math/blob/fe389df29ef3612a87b9ab1fbc8404c7fe98b5d5/research/nemenyi-gilbreath-marked-loss-independent-flank-exact-replay.md). In the stable-cap regime proved there (M greater than B_n+2B_(n-1), with B_j the central coefficient in row j-1), impose in addition that the full offset set be admissible at all primes. With H allowed to vary in that regime, the exact results are:

| Depth | 9 | 10 | 11 | 12 |
|---|---:|---:|---:|---:|
| Best smaller endpoint distance | 3 | 3 | 3 | 6 |
| One witnessing cap H | 1155 | 1155 | 4004 | 30030 |

In particular, [Euler's depth-nine witness](https://github.com/eliottcassidy2000/math/blob/821dd88868df723db1ba5a6caff4adb478a07089/research/euler-gilbreath-depth-nine-balanced-integer-witness-four.md) has a stable positive translate with score four but cannot pass mod 3 at any cap. The best passing score there is three. This is exact for admissible templates with a stable cap, not a statement that any of the witnesses occur on consecutive primes.

## The join

Choose the left endpoint of the **marked base gap** as the common offset zero, in half-gap units. On the left, accumulate negative gaps away from the mark and include zero. On the right, start at the marked gap, then accumulate positive gaps. Each offset is of the form uH+v, with integer u,v constant along that history in the stable regime. For each odd prime q at most n+2, and each proposed h=H mod q, a flank stores a bitset of allowable residues of the common offset zero. The right bitset is already translated by the marked gap; the left and right starts are not chosen separately. Intersect the masks at the **same h and the same residue**. Each q must have at least one passing pair; the pair can vary with q because CRT then supplies one common cap and start. Primes greater than n+2 cannot be covered by n+2 sites, and 2 imposes no condition because full gaps are even. For a given turn/loss and side, if two histories have identical full signatures, only the one with greater endpoint score is needed. This is an explicit residue form of the marked join also described in [Hadamard's wheel interface](https://github.com/eliottcassidy2000/math/blob/9c2b742d942d4b7af05b178559b8d7bb1e6b25aa/research/hadamard-gilbreath-unit-deficit-depth-nineteen-and-wheel-interface.md).

Witnesses, with H as above:
```
 9 : H-6,5,H-2,2,H,1,H,H,2,3
10 : 3,2,H,H,1,H,2,H-2,5,H-6,10
11 : H-4,H-3,H-2,H-1,H,1,2,1,H,1,2,3
12 : H-54,H-21,H-6,H-1,H,H,H,H,H,1,2,3,6
```
In the stable depth-nine unconstrained translate (word 5,H-2,2,H,1,H,H,H,H-1,H-4), the only relevant fact is that the listed word hits all three classes modulo 3 for every H residue. Standard CRT guards and a prime-tuples conjecture can be used to promote an admissible template to a consecutive-prime occurrence, but the proof does not assume that promotion.

## Replay

```js
function solve(n){
 const M=1000001,H=M+1,P=[3,5,7,11,13].filter(q=>q<=n+2);
 const A=Array.from({length:n+1},()=>new Int32Array(n));
 let w,side,j,records,best=-1;
 const L=new Int32Array(n),U=new Int32Array(n);
 function mask(gaps,side,mark){
  const b0=+(mark>M/2), u=[side?b0:0],v=[side?mark+1-b0*H:0],d=side?1:-1;
  for(const a of gaps){
    const b=+(a>M/2);
    u.push(u.at(-1)+d*b);v.push(v.at(-1)+d*(a+1-b*H));
  }
  const out=[];
  for(const q of P){
    const a=[];
    for(let h=0;h<q;h++){
      let bits=0;for(let i=0;i<u.length;i++){let x=(u[i]*h+v[i])%q;if(x<0)x+=q;bits|=1<<x;}
      a.push(((1<<q)-1)^bits);
    }
    if(!a.some(Boolean))return null;
    out.push(a);
  }
  return out;
 }
 function row(k,len){
  if(k===n){
    const mark=M-+(j===n), x=(len?A[k][len-1]:mark)+1, score=Math.min(x,H-x);
    if(score<=best)return;
    const m=mask(A[k].slice(0,len),side,mark);if(!m)return;
    const key=m.flat().join(","),old=records.get(key);
    if(!old||score>old.score)records.set(key,{score,m});
    return;
  }
  const grows=((w>>k)&1)!==side,lo=L[k],hi=U[k];
  if(grows)A[k+1][0]=lo;
  fill(k,len,+grows,0,grows?lo:hi);
 }
 function fill(k,len,z,i,a){
  if(i===len){row(k+1,z);return;}
  const b=A[k][i];
  if(a+b<=M){A[k+1][z]=a+b;fill(k,len,z+1,i+1,a+b);}
  if(b&&a>=b){A[k+1][z]=a-b;fill(k,len,z+1,i+1,a-b);}
 }
 function fits(a,b){
  return a.every((r,i)=>r.some((x,h)=>(x&b[i][h])!==0));
 }
 for(w=0;w<1<<n;w+=2)for(j=0;j<=n;j++){
  for(let k=0;k<n;k++){L[k]=+(k===j);U[k]=M-+(k<j);}
  side=0;records=new Map;row(0,0);
  const left=[...records.values()].sort((a,b)=>b.score-a.score);
  if(!left.length)continue;
  side=1;records=new Map;row(0,0);
  const right=[...records.values()].sort((a,b)=>b.score-a.score);
  for(const a of left){
    if(a.score<=best)break;
    for(const b of right){
      const score=Math.min(a.score,b.score);if(score<=best)break;
      if(fits(a.m,b.m)){best=score;break;}
    }
  }
 }
 return best;
}
if([9,10,11,12].map(solve).join()!=="3,3,3,6")throw Error("replay");
```
