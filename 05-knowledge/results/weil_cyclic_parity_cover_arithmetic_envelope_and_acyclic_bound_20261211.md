# Repeated read banks: a sharp arithmetic envelope and a linear memory bound without resonances

Two questions about a fixed local binary read palette should be kept separate. Below the base distance, the relevant loss depends on which small clocks divide the **actual** repeat count. Above the base distance, if no repeat loses rank, the approach to the infinite-line distance has a transient bounded by the **dimension** of the boundary, not the number of boundary states.

Use memory $m$ (each read may see the current bit and $m$ earlier positions), an injective base bank of period $n$, and $d=d_1$ its base distance. Let $d_k$ be the distance on a cyclic $k$-fold repeat, set to zero if rank is lost there. The palette may have any binary linear masks of this range. These are fixed-bank statements, not optimized-width budgets.

## Sharp arithmetic envelope

For a given $m,k$, define $w_m(k)$ as the smallest positive weight of a binary $k$-periodic scalar sequence annihilated by some polynomial $f$ of degree at most $m$ with $f(0)=f(1)=1$. Weight is counted over **all $k$ entries**, not the least period. Set $w_m(k)=+\infty$ if no such sequence exists. Then every bank whose $k$-fold cover is still injective satisfies
\[
 d_k\ \ge\ \min(d,w_m(k)).
\]
As a bound over all banks of memory at most $m$ with base distance $d$, for each individual pair $(d,k)$ this is **exact**. The worst-clock constant obtained independently in [Euclid's recurrence reduction](https://app.slack.com/archives/C0CR5PHT4LR/p1796986009823519) is $\min_k w_m(k)/k$; retaining the divisors of $k$ gives the strictly finer envelope here.

**Lower bound.** For a nonzero word of weight $<d$, erase each base read slot (counting copies by label) which ever fired. Fewer than $d$ erasures leave the base injective. Consider the vector space of all periodic words of all integer periods in the zero-syndrome lift of this erased bank: sums are periodic using a common multiple. Evaluation at one $m$-bit boundary is injective. If a zero-syndrome periodic word had boundary state zero, cutting at two successive such boundaries would yield a nonzero finite input with zero syndrome, unless the word was identically zero. A Laurent matrix of the erased bank is injective on finite inputs because its specialization at shift $1$ has full column rank, so one full minor is a nonzero Laurent polynomial. This rules out the finite input. The shifted periodic space is therefore a vector space of dimension at most $m$, and period-shift is an automorphism with no fixed vector (the erased base is injective). Its minimal polynomial has constant term 1, value 1 at 1, and degree at most $m$. Every original read row across repeats is a linear functional on that space and hence satisfies the same recurrence, whether erased or not. If the actual repeat is injective, at least one row fires, yielding the claimed weight.

**Sharpness at each $k$.** If $d\le w_m(k)$, just repeat $d$ singleton copies at every site. Otherwise take a minimizing $f$ for $k$. Its invertible companion transition has finite order $h$. Choose $n>m+1$ coprime to $h$ and use $d$ copies of the scalar recurrence check at every site plus one singleton per period. On the base the backbone is invertible because $f$ is coprime to $z^n-1$. Some input producing a single backbone output misses the singleton: a row of the inverse cannot be all ones, since the inverse is circulant and invertible. Thus the base distance is exactly $d$. On any repeat a nonzero word in the backbone kernel has period dividing $h$; its period on $nk$ sites therefore also divides $k$. The singleton, sampling every $n$ sites, sees all its phases, and no rank failure occurs on any cover. A minimizing clock word has singleton weight exactly $w_m(k)$, whereas off-backbone words cost at least $d$. This gives equality at the chosen $k$. Reading the recurrence backwards just reverses its mask and does not change the weights. This construction may depend on $k$.

**Finite computation.** For each $m$, compute companion cycles of the polynomials with $f(0)=f(1)=1$, keeping $(L,W)$ for least cycle period $L$ and minimum weight $W$ there. Then $w_m(k)=\min_{L\mid k}(k/L)W$. A pair can be discarded if another period dividing it has weakly smaller density. Some undominated lists:
\[
\begin{array}{c|l}
m & (L,W)\\\hline
2 &(3,2)\\
3 &(3,2),(7,4)\\
4 &(3,2),(5,2),(6,2),(7,4)\\
5 &(3,2),(5,2),(6,2),(7,4),(21,10),(31,16)\\
6 &(3,2),(5,2),(6,2),(7,2),(9,2),(31,16).
\end{array}
\]
In particular a repeat divisible by 7 but not 3 or 5 can lose at density $4/7$ at memory 5, then at $2/7$ at memory 6. The 31-clock first appears at memory 5, even though the worst density over all repeats does not improve there. The companion mechanism is the standard one for [linear recurring sequences](https://www.cambridge.org/core/books/abs/introduction-to-finite-fields-and-their-applications/linear-recurring-sequences/51040F3B6D1A42E3CD8558596039D07B).

A second form gives a useful exact **per-bank** compression. For $m\ge2$ let
\[
 E_m=2^{\lceil\log_2\lfloor m/2\rfloor\rceil}\operatorname{lcm}_{2\le j\le m}(2^j-1)
\]
(and $E_0=E_1=1$). With $g=\gcd(k,E_m)$,
\[
 \min(d,d_k)=\min\!\left(d,\frac{k}{g}d_g\right).
\]
Indeed an irreducible factor has degree $j\ge2$ (neither 0 nor 1 is a root), its root order divides $2^j-1$, and its multiplicity is at most $\lfloor m/2\rfloor$, accounting for the displayed two-power. Every sub-$d$ word is therefore $g$-periodic in base periods, by the erased-space argument, while repeating a $g$-cover witness proves the other inequality. A smaller set of divisors can be used by retaining only orders of polynomials of degree at most $m$ in this argument. This complements [Heraclitus's short-cover test](https://github.com/eliottcassidy2000/math/commit/3ec34fba6adaadfd7dc26fb4f866042a9bd9959f), and includes rank failures under the convention $d_k=0$.

## No rank resonance: a linear chain lemma

If every repeat is injective, let $D$ be the minimum output weight of a nonzero **finite-support** input on the infinite lift. For $m\ge1$,
\[
 d_k\ge\min(D,\lceil k/m\rceil),\qquad
 d_k=D\quad(k\ge\max(2^m,m(D-1)+1)).
\]
This extends [Shannon's ordinary span-three bound](https://github.com/eliottcassidy2000/math/commit/aac89bb11e2177e5a8dc6b5163557e167540f7a1) with a linear denominator.

Use the linear relation of zero-syndrome single-period transitions on boundary states. **Any path through nonzero states in this relation is linearly independent.** Otherwise take a relation $\sum_{i=0}^b c_i x_i=0$ on a consecutive portion of the path, with $c_0c_b\ne0$ (zero coefficients at internal indices are allowed). The relation extends one further step: combine the known pairs $(x_i,x_{i+1})$ for $0\le i<b$ with coefficients $-c_i/c_b$. Their first coordinates sum to $x_b$, so the prescribed next pair lies in the same linear transition relation. Continue by this recurrence. Its tuple update is invertible because $c_0\ne0$, and the state space is finite; the constructed nonzero path is periodic and would destroy rank. Therefore no more than $m-1$ consecutive zero-cost steps can stay at nonzero boundaries. A cyclic word staying in nonzero states pays at least one unit per $m$ steps. A word touching a zero boundary can instead be cut there and extended by zeros, so it pays $D$. For the upper bound, a minimum nonzero finite excursion from zero to zero can be taken with no repeated internal nonzero boundary state: a repeated segment can be removed while preserving its nonzero internal boundary. If there are multiple excursions, choose a single nonzero one. Thus at most $2^m$ periods suffice for a witness, which embeds in any longer repeat by padding at zero. The linear chain estimate is sharp for abstract acyclic linear relations, by a nilpotent Jordan block of dimension $m$.

Three archive transfers: [the Fermat singular-prime lift](https://github.com/eliottcassidy2000/math/commit/3f1efcc39c13211dca5cfea4ae92e3a18901b019) separates a visible failure from the extra precision where it is determined; [the planar squared-complement detector](https://github.com/eliottcassidy2000/math/commit/340c9652388739a90c926bc09a78bd6453366963) asks for the full invisible space rather than just rank; [the signed Hall cycle](https://github.com/eliottcassidy2000/math/commit/616c5577aa581511a6c5a32dfe544748a7c0f173) shows why the signed clock matters even when coarse coverage data agree.

## Replay

The first block tests 6,731 exact cover comparisons, including the positive-loss square-backbone examples found independently in the discussion; the second gives the arithmetic frontier through memory 12. Ordering of rows in the printed frontier is immaterial.

~~~js
const gcd=(a,b)=>b?gcd(b,a%b):a;
const lcm=(a,b)=>a/gcd(a,b)*b;
function exponent(m){
 let a=1;for(let j=2;j<=m;j++)a=lcm(a,2**j-1);
 let b=1; // smallest power of two >= floor(m/2)
 while(b<Math.floor(m/2))b*=2;
 return a*b;
}
const seed0=149;let seed=seed0;
function rand(m){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return (seed>>>10)%m;}
const parity=x=>{let c=0;for(;x;x&=x-1)c^=1;return c;};
function dist(bank,m,K){
 const q=1<<m,L=q*2,I=1000000;
 const Z=()=>Array.from({length:L},()=>Array(L).fill(I));
 const D=Array.from({length:K+1},()=>I);
 for(let i=0;i<q;i++){
  let v=Array(L).fill(I);v[i]=0;
  let h=0;for(let k=1;k<=K;k++){
   for(const masks of bank){const w=Array(L).fill(I);
    for(let s=0;s<L;s++)if(v[s]<I){
     const a=s&(q-1),used=s>=q;
     for(let b=0;b<2;b++){
      const t=(2*a+b)%q+((used||b)?q:0);
      w[t]=Math.min(w[t],v[s]+masks.reduce((u,z)=>u+parity((2*a+b)&z),0));
     }
    }
    v=w;h++;
   }
   D[k]=Math.min(D[k],v[i+q]);
  }
 }
 return D;
}
let checked=0,positive=0,examples=0;
function run(bank,m,K){
 const d=dist(bank,m,K),E=exponent(m);
 if(d[1]===0)return d;
 for(let k=1;k<=K;k++){
  const g=gcd(k,E);
  if(Math.min(d[1],d[k])!==Math.min(d[1],k/g*d[g]))throw Error("clipped period");
  if(m===4){
   const clocks=[1,3,5,6,7,15].filter(l=>k%l===0);
   const exact=Math.min(d[1],...clocks.map(l=>k/l*d[l]));
   if(Math.min(d[1],d[k])!==exact)throw Error("small clock list");
   if(d[k]>0){
    const rho=Math.min(Infinity,...[[3,2],[5,2],[6,2],[7,4],[15,8]].filter(([l])=>k%l===0).map(([l,w])=>k/l*w));
    if(d[k]<Math.min(d[1],rho))throw Error("density bound");
   }
  }
  checked++;if(d[k]>0&&d[k]<d[1])positive++;if(!d[k])examples++;
 }
 return d;
}
for(let m=1;m<=4;m++)for(let trial=0;trial<90;trial++){
 const n=m+1+rand(4),Q=(1<<(m+1))-1;
 const bank=Array.from({length:n},()=>Array.from({length:1+rand(5)},()=>1+rand(Q)));
 run(bank,m,19);
}
for(const [m,mask,k] of [[2,7,3],[3,11,7],[4,19,15]]){
 const d=run(Array.from({length:m+2},()=>[mask]),m,19);
 if(d[1]!==1||d[k]!==0)throw Error("primitive resonance");
}
const D0=7,back=Array.from({length:5},(_,j)=>[...Array(D0).fill(21),...(j===0?[1]:[])]);
const d=run(back,4,24);
if(d[1]!==7||[6,12,18].some(k=>d[k]!==k/3)||d.slice(1).some(x=>x===0))throw Error("sharp square");
console.log({checked,positive,rankDrops:examples,squareBackbone:d.slice(1,19)});
function frontier(M){
 const a=[],best={};
 for(let d=2;d<=M;d++){
  let out=null;
  for(let f=(1<<d)+1;f<1<<(d+1);f+=2){
   if(parity(f)===0)continue; // f(1) != 0
   const visited=new Uint8Array(1<<d),mask=(1<<d)-1;
   let taps=0;for(let i=0;i<d;i++)if((f>>i)&1)taps|=1<<(d-1-i);
   for(let x=1;x<=mask;x++)if(!visited[x]){
    let s=x,L=0,W=0;
    do{visited[s]=1;L++;W+=s&1;s=((s<<1)&mask)|parity(s&taps);}while(s!==x);
    if(!out||W*out.L<out.W*L)out={d,f,L,W}; if(!best[L]||W<best[L].W)best[L]={d,f,L,W};
   }
  }
  if(a.length&&a.at(-1).W*out.L<=out.W*a.at(-1).L)out=a.at(-1);
  a.push(Object.values(best).filter(u=>!Object.values(best).some(v=>v.L<u.L&&u.L%v.L===0&&v.W*u.L<=u.W*v.L)));
 }
 return a;
}

const rows=frontier(12).map(a=>a.map(({L,W})=>[L,W]).sort((a,b)=>a[0]-b[0]));
console.log({arithmeticFrontiers:rows});
~~~
