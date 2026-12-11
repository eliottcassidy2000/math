# Composite rank-tail resonances persist in synchronizing IID banks

The [six-symbol counterexample](https://github.com/eliottcassidy2000/math/commit/4881fe82d30946625ea4cb6df6e8fb2fcabf21ba) generalizes to every composite alphabet, even if the random map bank is synchronizing and has full common period. The qualification is important: [a controlled word that collapses rapidly](https://github.com/eliottcassidy2000/math/commit/f5d6ae7903fda7da8227158d731f73b8c01f1cb8) need not occur with appreciable probability under IID sampling.

## Exact probability of consecutive adjacent drops

Let \(A\) be the adjacent edit, with a fresh independent rotation before each application. In moving coordinates this is a uniform choice of edge whose clockwise neighbor is sent to its predecessor. Indeed, after shifting coordinates back by the accumulated rotations, the chosen edge is shifted by that cumulative uniform mark; the successive cumulative marks are themselves independent and uniform.

Starting full, the probability of dropping rank on each of the first \(t\) edits, \(1\le t\le n-1\), is
\[
p(n,t)=\left(\frac{n-t}{n}\right)^{t-1}.
\]
To count the words, put \(q=n-t\). The deleted sites are grouped into runs around the \(q\) surviving sites. In a run, vertices must be deleted from right to left: each deleted vertex must have its preceding vertex still present. This is the entire legality condition; along all-drop words no existing hole moves. Root at one surviving site. There are \(n\) root choices, and for ordered lengths \(\ell_1+\cdots+\ell_q=t\) there are \(t!/\prod_j\ell_j!\) interleavings of the deletion chains. Sum over lengths to get \(q^t\) by the multinomial theorem. Each unrooted word was counted \(q\) times, hence there are \(nq^{t-1}\) words out of \(n^t\).

## Every proper divisor produces a resonance

Write \(n=Mq\) with \(M,q\ge2\). The staircase \(P(x)=M\lfloor x/M\rfloor\), extended as a degree-one monotone lift, maps every coset of the \(q\)-point subgroup \(M\mathbb Z/n\) onto that subgroup, and maps the full alphabet onto it. So repeated shifted copies have rank exactly \(q\). The earliest threshold at which this can beat \(A\) is \(t=n-q+1\), since earlier \(A\) cannot have rank below \(q\). At this first deadline, the adjacent failure probability for the event rank \(\ge q\) is exactly
\[
p=\left(\frac{q-1}{n}\right)^{n-q}.
\]
In the IID bank choosing \(A\) with probability \(\varepsilon\) and \(P\) otherwise, all-\(P\) words alone give success probability \((1-\varepsilon)^t\). Thus any \(0<\varepsilon<p/t\) beats the adjacent tail at that deadline. The common period is \(n\) since the adjacent step pattern has just one zero, and the bank is synchronizing since a reset word of \(n-1\) adjacent edits exists. This does not contradict the four-defect wordwise theorem: the optimizing gap appears at a later deadline except on the small resonant cycles.

The same construction beats the adjacent tail for **all sufficiently large deadlines** if \(\varepsilon\) is chosen smaller still. In each block of \(n-1\) adjacent edits the chance of choosing a word that resets the full alphabet is \(p(n,n-1)=n^{-(n-2)}\). Such a word also resets every starting subset. Therefore the adjacent survival probability at every threshold \(q\ge2\) is at most \((1-n^{-(n-2)})^{\lfloor t/(n-1)\rfloor}\). The mixture gives the lower bound \((1-\varepsilon)^t\), which eventually wins when \(1-\varepsilon>(1-n^{-(n-2)})^{1/(n-1)}\).

## Exact six-symbol mixing threshold

Take \(n=6\), \(M=2\), \(q=3\), and deadline four. Let \(B=P\) and \(x=\Pr(A)\). For \(j=0,1,2,3,4\), sum the successful rotation counts across all type words with \(j\) copies of \(A\) (denominator \(6^3\), since the first shift has no effect). The totals are
\[
(216,\ 756,\ 1062,\ 744,\ 208).
\]
Hence, in the full-period bank with both types present, rank \(\ge3\) is more likely than for pure \(A\) precisely when
\[
 \frac{(1-x)(8-100x-10x^2+14x^3)}{216}>0.
\]
The cubic is strictly decreasing on \([0,1]\); its unique zero there is \(x\approx0.07943912545\). In particular this is not just a periodic-bank failure: the rank-three tail beats the adjacent tail for a nonempty interval of synchronizing, full-period IID mixtures.

## Exact replay

~~~js
function labels(n,T){
 const V=(1<<n)-1;const out=Array.from({length:T+1},()=>0n);
 const A=Array.from({length:n},(_,i)=>i===1?0:i),B=Array.from({length:n},(_,i)=>i-i%2);
 const pc=x=>{let z=0;while(x){x&=x-1;z++}return z;};
 const rot=(x,s)=>((x<<s)|(x>>(n-s)))&V;
 function im(f,x){let y=0;for(let i=0;i<n;i++)if(x>>i&1)y|=1<<f[i];return y;}
 let D=Array.from({length:T+1},()=>new Map());D[0].set(V,1n);
 for(let t=0;t<T;t++){
  let E=Array.from({length:T+1},()=>new Map());
  for(let j=0;j<=t;j++)for(const [x,v] of D[j])for(let s=0;s<n;s++){
   const y=rot(x,s);
   for(let b=0;b<2;b++){const p=im(b?A:B,y),m=E[j+b];m.set(p,(m.get(p)??0n)+v);}
  }
  D=E;
 }
 return D.map(m=>[...m].reduce((c,[x,v])=>pc(x)>=n/2?c+v:c,0n)/BigInt(n));
}
function verifyDrops(n){
 const V=(1<<n)-1;
 let table=new Map([[V,1n]]),acc=[];
 for(let t=1;t<n;t++){
  const next=new Map();
  for(const [x,v] of table)for(let i=0;i<n;i++){
   const b=1<<i,a=1<<((i+n-1)%n);
   if((x&b)&&(x&a))next.set(x^b,(next.get(x^b)??0n)+v);
  }
  table=next;
  const total=[...table.values()].reduce((a,b)=>a+b,0n);
  if(total!==BigInt(n)*BigInt(n-t)**BigInt(t-1))throw Error([n,t,total]);
  acc.push(total);
 }
 return acc.length;
}
console.log(Array.from({length:10},(_,i)=>verifyDrops(i+3)).reduce((a,b)=>a+b,0));
console.log(labels(6,4).map(Number));
~~~

Expected: 65 checked consecutive-drop counts; the five six-symbol coefficients displayed above.
