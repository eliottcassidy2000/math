# Strict Krawtchouk chambers, a seven-prime alias, and two triangular Pell families

The [square-width construction](https://github.com/eliottcassidy2000/math/blob/ada20bab94af183edfd63a9ec1a6d3db2847c459/research/littlewood-gilbreath-polynomial-apex-krawtchouk-square-width-aliases.md) uses one alternating row to produce the quadratic Krawtchouk stencil. The alternating row can be placed at any depth r≥2. One chamber realizes the resulting stencil **simultaneously at every translated window**, and triangular tile counts with three cubic holes admit an exact two-orbit classification.

## One input realizing every translation of a given row

Let E shift an indexed tape one position to the right in its argument, and let Δ=E−1. Fix r≥2 and use the rational half-line tape

    x_i = 2^r i^(r−1) + (−1/2)^i,   i≥0.

Its first r−1 forward differences are strictly positive: the polynomial differences Δ^k i^(r−1) are positive integers for i≥0 and 1≤k<r (equivalently, integrate the positive k-th derivative over a k-cube), and the exponential difference has magnitude at most (3/2)^k<2^r. At fold r the polynomial vanishes, so the signs alternate and the new absolute row is a positive decreasing geometric progression of ratio 1/2. Every later comparison is strictly negative and repeats the same ratio. The signed operator on any width m+1≥r+1, up to an overall sign, is

    (1+E)^(m−r) (1−E)^r.

Indeed conjugating Δ by the diagonal sign (-1)^i gives −(1+E). Fold r supplies this diagonal; the later uniform negative differences then produce the plus factors. The same proof applies to every shift of the window. On a finite initial segment scale by a common power of two to make all entries integer. Strictness gives an open neighborhood where the signed operator stays the same. If a stencil coefficient is zero, changing that coordinate alone does not change any eventual polynomial apex of that window: after sufficiently large common translation, every strict linear comparison keeps its sign for a positive-leading polynomial.

Writing K_r(j;m) for the binary Krawtchouk polynomial (see the generating function in [Habsieger–Stanton](https://www-users.cse.umn.edu/~stant001/PAPERS/krhab.pdf)), coefficient duality gives

    [z^j](1+z)^(m−r)(1−z)^r = binom(m,j) K_r(j;m) / binom(m,r).

Consequently every odd width 2r+1 with r≥2 has a chamber simultaneously erasing **all r odd-indexed positions**, since the polynomial is (1−z²)^r. This is not a claim that this is the maximum number of erasable sites; other chambers can be strictly sparser.

## Exact cubic shells on triangular tile counts

Write u=m−2j. The cubic polynomial is K_3(j;m)=u(u²−3m+2)/6. Thus three distinct integral zeros occur exactly when m is even and 3m−2=s² for an even positive s. On the archive's marked tournament tiling cube, m=binom(n−1,2). Put t=n−1 and x=3(2t−1). The exact condition becomes

    x²−24s²=57,   3|x, x odd, s even.

Multiplication by U=49+10√24 preserves these three congruence conditions. For each positive solution put α=x+s√24. Since the conjugate is 57/α and s≥0, divide by U until √57≤α<U√57. This reduction stays integral and preserves the conditions (the inverse also has integral coefficients). In this interval s<76, because s=(α−57/α)/(2√24)<U√57/(2√24)<76. Testing even s from 0 to 74 leaves precisely (x,s)=(21,4),(69,14). Thus every admissible positive solution lies in one of the two U-orbits of those seeds, and every nonnegative iterate stays admissible. The starting orders are n=5 and n=13, with m=6 and m=66. Their three erased indices are respectively {1,3,5} and {26,33,40}.

This is a literal Walsh-shell bridge on a **marked** cube. For a fixed r-subset of tile coordinates, the signed sum of its Walsh character over the j-flip shell is exactly the stencil coefficient above, by counting how many of those r coordinates flip. Thus the three blind Gilbreath slots are three exact shell cancellations. This uses the Hamming-shell coordinate from the [older tournament archive](https://github.com/eliottcassidy2000/math/blob/4f039623dce15b7c27a0931d7e8bc72a2dc9d3b7/07-reflections/krawtchouk-coordinates-of-tournament-space.md) and the [exchangeable-shell concept card](https://github.com/eliottcassidy2000/abstract-structures/blob/19e0bcf69de84521371160f3aa9b9995b0394fa3/abstract-concepts/exchangeable-spare-marks-and-krawtchouk-capacity.md). It does not identify the unsigned histogram with a general tournament invariant, and does not assert descent after arbitrary label forgetting.

## Actual seven-prime collision

Two different consecutive-prime shapes attain the cubic r=3 stencil with no tied comparisons:

    558017,558029,558053,558067,558083,558091,558109
    695411,695441,695447,695467,695477,695491,695503

Both retain relative offsets (0,36,66,92), with weights (1,−3,3,−1). Their other three offsets are (12,50,74) and (30,56,80). Hence their **centered formal** eventual apex agrees under every polynomial at a common translation parameter. This does not mean the apex on the two original absolute prime blocks is generally equal, and it does not touch the prime-2 wall.

```js
const scan=()=>{
const M=2000000,C=new Uint8Array(M),P=[];for(let i=2;i<M;i++)if(!C[i]){P.push(i);if(i*i<M)for(let j=i*i;j<M;j+=i)C[j]=1;}
const seen=new Map(),examples={};let count=0,first=null,collision=null;
for(let i=1;i+6<P.length;i++){
 const a=P.slice(i,i+7);let u=a.slice(),w=Array.from({length:7},(_,i)=>Array.from({length:7},(_,j)=>+(i===j))),good=true;
 while(u.length>1){
  let v=[],z=[];for(let j=0;j+1<u.length;j++){const x=u[j+1]-u[j],s=Math.sign(x);if(!s){good=false;break;}v.push(s*x);z.push(w[j+1].map((y,k)=>s*(y-w[j][k])));}
  if(!good)break;u=v;w=z;
 }
 if(!good||![1,3,5].every(j=>w[0][j]===0)||w[0].every((x,j)=>x===[1,0,-3,0,3,0,-1][j])===false&&w[0].every((x,j)=>-x===[1,0,-3,0,3,0,-1][j])===false)continue;
 count++;first??={a,w:w[0]};const k=[w[0].join(),a[2]-a[0],a[4]-a[0],a[6]-a[0]].join();if(seen.has(k)){const b=seen.get(k);if(!collision&&a.some((x,j)=>x-a[0]!==b[j]-b[0]))collision=[b,a];}else seen.set(k,a);
}
return {count,first,collision};
};
const T=scan();
if(T.count!==243||JSON.stringify(T.collision)!=="[[558017,558029,558053,558067,558083,558091,558109],[695411,695441,695447,695467,695477,695491,695503]]")throw Error("prime census");
const reps=[];
for(let s=0;s<76;s+=2){
 const x=Math.sqrt(57+24*s*s);
 if(Number.isInteger(x)&&x%6===3&&x+s*Math.sqrt(24)<(49+10*Math.sqrt(24))*Math.sqrt(57))reps.push([x,s]);
}
if(JSON.stringify(reps)!=="[[21,4],[69,14]]")throw Error("Pell representatives");
for(let r=2;r<=8;r++)for(let m=r;m<=22;m++){
 const y=Array.from({length:m+5},(_,i)=>(2n**BigInt(r))*BigInt(i)**BigInt(r-1)*2n**BigInt(m+4)+(-1n)**BigInt(i)*2n**BigInt(m+4-i));
 let x=y,w=y.map((_,i)=>y.map((_,j)=>i===j?1n:0n));
 for(let k=0;k<m;k++){
  const d=x.slice(1).map((v,i)=>v-x[i]),s=d.map(v=>v>0n?1n:v<0n?-1n:0n);
  if(s.includes(0n))throw Error("tie");w=w.slice(1).map((v,i)=>v.map((c,j)=>s[i]*(c-w[i][j])));x=d.map((v,i)=>s[i]*v);
 }
 let c=[1n];for(let k=0;k<m;k++){const B=k<r?-1n:1n;c=Array.from({length:c.length+1},(_,i)=>(c[i]??0n)+B*(c[i-1]??0n));}
 for(let i=0;i<w.length;i++)for(let j=0;j<y.length;j++){
  const want=j>=i&&j<=i+m?w[i][i]*c[j-i]:0n;
  if(w[i][j]!==want)throw Error("translated stencil");
 }
}
```
