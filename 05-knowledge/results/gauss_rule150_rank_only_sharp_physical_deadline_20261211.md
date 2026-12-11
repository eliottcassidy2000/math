# Rule 150: the first rank-only physical sampling time is 2B−2

For the path strip of width h=3B−1, B a power of two at least 2, start with an arbitrary binary state and allow at most one physical site read at each integer tick. To reconstruct the whole state **at time T**, one needs at least D=rank(L^T) bits, where L is the fixed-zero-boundary Rule 150 operator. The earliest T at which D bits suffice is **2B−2**. The result includes adaptive site selection and adaptive decisions to skip a tick. At width 47 this gives 17 reads at tick 30; at width 191 it gives 65 reads at tick 126. This is a sharp read-budget threshold, not a claim that no earlier decoder with more reads exists. The [earlier contemporaneous result](gauss_rule150_exact_width47_and_idle_dyadic_seed_20261211.md) gives 27 reads at ticks 0–26 for width 47.

More precisely, call a row clean at T if its bit is a linear function of the time-T state. At most one per tick, the maximum independent clean rank for 0≤T≤2B is

    min(T+1, B+1, 3B−1−T).

The schedule below is explicit. It also gives exactly B clean independent reads at 2B−1, and B−1 at 2B or any later deadline.

## Why no rank-only adaptive schedule can start sooner

Use the endpoint cyclic module A=F₂[X]/F_(3B)(X+1), with Y=X+1 and F_0=0, F_1=1, F_(i+1)=Y F_i+F_(i−1). The endpoint is cyclic because its successive iterates have triangular support with leading site 1,2,…,h. Site i at time j has row X^j F_i(Y). Doubling gives F_(2i)=Y F_i² and F_3(Y)=X², hence the modulus is X^(2B) Y^(B−1). The time-T row space is X^T A, of dimension D=3B−1−T for 0≤T≤2B.

For site i, the X valuation of F_i(Y) is zero unless 3 divides i; if 3 divides i it is 2^(1+v₂(i)). Indeed for odd i use Y=u+u^(-1) near an element u of order 3: Y F_i(Y)=u^i+u^(-i)=u^(-i)(u^i+1)², and the coordinate change has nonzero derivative. The doubling identity then gives the even case. The maximum possible valuation among 1≤i<3B is B, attained at i=3B/2. A clean read must therefore occur at j≥T−B. There are at most B+1 such ticks.

On the all-zero transcript of any adaptive decoder, its fixed sequence of rows must span the whole time-T row space, since the common nullspace of those rows must be in the nullspace of L^T. With at most D rows, its span must equal the target, so every row is clean. For T<2B−2, D>B+1, proving the lower bound without a restriction on adaptivity.

## The construction, including the last two bits

Dividing clean rows by X^T identifies the target with F₂[X]/(X^(2B−T) Y^(B−1)). For each d=B/2,B/4,…,1, at ticks T−2d+a for 0≤a<d probe site 3d. Omit negative ticks. Since F_(3d)=X^(2d)Y^(d−1), the normalized rows are X^a Y^(d−1). Their leading degrees run once through 0,…,B−2 when the ladder is complete. Any retained subset remains independent.

At T=2B−2 the remaining quotient has modulus X²Y^(B−1), of degree B+1. Its last two coefficients are supplied as follows.

* If B≡2 mod 3, read site B+1 at both ticks T−1 and T. Its polynomial has valuation 2 and degree B, so the normalized rows have degrees B−1 and B.
* If B≡1 mod 3 (so B≥4), read B+5 at T−1 and B at T. The second row is Y^(B−1). For the first row use F_(B+5)(Y)/X, which has only odd powers of X, degree B+3, and coefficient 1 at X^(B+1). Indeed the two highest terms of F_(B+5)(Y) are Y^(B+4) and Y^(B+2), and binomial(B+4,2) is even. Modulo X²Y^(B−1), the monomial X^(B+3) reduces to X³, while X^(B+1) reduces to X²+⋯+X^B. Thus the first row has coefficient 1 at X^B, independently of the second.

The same normalized rows remain independent for smaller T, since the modulus at the threshold divides the larger modulus at smaller T. Omit negative ticks among the final probes as well. For T=2B−1, keep the ladder and add site B at T. For T=2B, the ladder alone suffices. After that, shift the entire terminal schedule forward by T−2B; the stable row space is unchanged.

## Exact replay

This uses the physical evolution, not the cyclic-module calculation. It checks all 1,028 pairs (B,T) for powers 2 through 256 and 0≤T≤2B.

~~~js
function schedule(B,T){const s=Array(T+1).fill(0);for(let d=B/2;d>=1;d/=2)for(let a=0;a<d;a++){let j=T-2*d+a;if(j>=0)s[j]=3*d;}
if(T<=2*B-2){const i=B%3===2?B+1:B+5;if(T)s[T-1]=i;s[T]=B%3===2?i:B;}
else if(T===2*B-1)s[T]=B;
return s;}
function run(h,S,T){const M=(1n<<BigInt(h))-1n; const row=Array.from({length:T+1},()=>[]);for(let k=0;k<h;k++){ let x=1n<<BigInt(k);for(let t=0;t<=T;t++){row[t][k]=x;x=((x<<1n)^x^(x>>1n))&M}} const bas=(X)=>{const b=new Map();for(let x of X)while(x){const p=x&-x;if(b.has(p))x^=b.get(p);else {b.set(p,x);break}}return b.size};const rr=S.map((x,j)=>row[j][x-1]);return {rank:bas(rr),target:bas(row[T]),all:bas(rr.concat(row[T])),row,bas};}
let checks=0;
for(let B=2;B<=256;B*=2) for(let T=0;T<=2*B;T++){
  const S=schedule(B,T), {row,bas,target}=run(3*B-1,[],T);
  const rows=S.flatMap((i,j)=>i?[row[j][i-1]]:[]);
  const rank=bas(rows);
  if(rank!==rows.length || rank!==Math.min(T+1,B+1,target))
    throw Error(JSON.stringify({B,T,rank,target}));
  if(rank===target && bas(rows.concat(row[T]))!==target) throw Error("bad span");
  checks++;
}
if(checks!==1028) throw Error("bad check count");
~~~
