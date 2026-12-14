# Two marked replicas read the derivative of the Pascal wheel enumerator

This extends the [fixed-codimension repeated-dual formula](https://github.com/eliottcassidy2000/abstract-structures/commit/969ac1fd65bdb7f02d57ded4d71be2191cf1ebe9) from asymptotic tag uniformity to an exact finite marked formula. One nonzero tag is *exactly* uniform. Two tags at the same digit address test a different statistic from the unmarked count.

Let p be odd, L a power of p, s the codimension of the Newton wheel, h the smallest p-power ≥s, and q=L/h. Assume q≥2 to read two distinct replicas. The dual consists of q identical copies of a small Newton code D of dimension s on h positions. Put
```
W(z) = Σ_(y∈D) z^wt(y),       z=(−1/(p−1))^q,
S=W(z),                      T=z W′(z)/h.
```
Choose a uniformly random word of the original wheel conditioned to be nonzero at every position. For a fixed address i in [0,h−1], specify t nonzero colors a_1,…,a_t at t distinct replicas of i. Set f=1 if their sum is zero mod p and f=−1/(p−1) otherwise. Then the probability of those exact tags is
```
(p−1)^(-t) [1 + ((−1)^t(p−1)^t f−1) T/S].
```
Thus for a pair at the same address the probability that the two colors cancel is
```
(1 + p(p−2) T/S)/(p−1),
```
in place of the independent prediction 1/(p−1). For s=2, p=3, L=9, exactly 36 of 62 rootless wheels have cancellation on a matched pair: probability 18/31 rather than 1/2. In contrast for s=1, p=3, L=3 the cancellation probability is zero. The first dependence need not be an excess.

## Proof
In Fourier counting the unmarked product contributes z^wt(y) after normalization over nonzero colors. At a marked cell with y_i≠0 replace the nonzero-color character mean −1/(p−1) with the character evaluated at the specified color. The product of replacements across the t replicas is (−1)^t(p−1)^t times the character evaluated at y_i Σ a_j. For y_i=0 no change occurs. Among terms with y_i≠0, average over multiplication of the whole dual word by nonzero scalars, which preserves weight and yields either 1 or −1/(p−1) according to that sum. This gives the formula with T initially replaced by the sum of z^wt(y) restricted to y_i≠0.

Cyclic translation of the address i modulo h preserves D: Newton translation by one is triangular in degree, and the evaluations of all used Newton polynomials are periodic modulo h by Lucas. Therefore that restricted sum is independent of the address. Summing it over all h addresses gives zW′(z), proving the claim. For t=1 the correction vanishes (also directly by scalar symmetry). Since q is odd, for large q the sign of the pair's departure is the parity sign of the smallest positive dual weight, and the leading coefficient records its total incidence across addresses.

**Inverse read.** At each period, the unmarked rootless count gives W(z), by the inherited exact counting formula. The matched-pair cancellation count then gives W′(z) as well. With W(0)=1, at most ceil(h/2) usable distinct periods suffice to recover W by Hermite interpolation, rather than h+1 values without using any known coefficients. Indeed a difference polynomial of degree ≤h would otherwise have a root at 0 and double roots at every sampled z, exceeding its degree. This is an exact finite information statement, not a numerical-stability guarantee or a prime-occurrence result. It is a direct example of a small relative-order mark exposing a first derivative that a scalar aggregate forgets.

## Exact replay
The following checks 140 tagged configurations from five models, enumerating 2,568 nonzero tapes.
```js
const bin=(n,k)=>{let x=1;for(let i=1;i<=k;i++)x=x*(n-i+1)/i;return x;};
let models=0,rows=0,tests=0,examples=[];
for(const [p,L,s] of [[3,3,1],[3,9,1],[3,9,2],[3,9,3],[3,9,4],[5,5,1]]){
 let h=1;while(h<s)h*=p; if(h>=L)continue;
 const q=L/h,k=p-1,tag=new Map(), W=Array(h+1).fill(0n);let Z=0;
 for(let n=0;n<p**s;n++){
  let d=n,c=[];for(let j=0;j<s;j++){c.push(d%p);d=Math.floor(d/p);}
  let w=0;for(let i=0;i<h;i++)if(c.reduce((v,a,j)=>v+a*bin(i,j),0)%p)w++;
  W[w]++;
 }
 let S=0n,T=0n;
 for(let w=0;w<=h;w++){const v=BigInt((-1)**(q*w))*BigInt(k)**BigInt(L-q*w)*W[w];S+=v;T+=BigInt(w)*v;}
 T/=BigInt(h);
 const a=[];
 function rec(){
  if(a.length<L){for(let v=1;v<p;v++){a.push(v);rec();a.pop();}return;}
  rows++;
  for(let j=0;j<s;j++)if(a.reduce((z,v,i)=>z+v*bin(i,j),0)%p)return;
  Z++;for(let t=1;t<=Math.min(q,3);t++){
   const xs=Array.from({length:t},(_,i)=>a[i*h]);
   const sig=xs.join(",");tag.set(sig,(tag.get(sig)||0)+1);
  }
 }
 rec();
 const z=BigInt(Z);
 for(let t=1;t<=Math.min(q,3);t++){
  function test(xs){if(xs.length<t){for(let i=1;i<p;i++)test([...xs,i]);return;}
   const same=xs.reduce((a,b)=>a+b)%p===0;
   const C=BigInt((-1)**t*(same?k**t:-(k**(t-1)))-1);
   const hit=BigInt(tag.get(xs.join(","))||0);
   if(hit*BigInt(k)**BigInt(t)*S!==z*(S+C*T))throw Error("tag");
   tests++;
  }
  test([]);
 }
 if(p===3&&L===9&&s===2)examples=[Z,(tag.get('1,2')||0)+(tag.get('2,1')||0)];
 models++;
}
console.log({models,rows,tests,examples});
```
