# Which primes force the holes in the six 106-span tapes?

The [45-tape primality census](https://github.com/eliottcassidy2000/math/blob/119dd4c7b93ddc49cc48adb2cb60aea78a7d07ac/research/gilbreath-minimal-span-tapes-prime-realization-through-ten-billion.md) found no consecutive-prime realization of the shortest admissible tapes through its starting-height cap. This is a different exact test: keep the six 106-span tapes in that paper's order, and ask for a residue class of starts that **forces every off-tape site composite solely by a bounded wheel**, while preserving all marked sites on that wheel.

The minimum largest wheel prime for each tape is
```
37, 37, 37, 31, 37, 31.
```
The fourth and sixth tapes have especially short certificates. For the sixth, all odd starts in
```
n ≡ 11110339237 (mod 200560490130)
```
have every off-tape site in the interval composite (for n>31). The marked offsets are 0,4,12,22,40,46,54,60,64,72,90,100,106. None is forced composite by the wheel. For the fourth tape, one corresponding class is 129602305687 modulo the same primorial. Those are explicit classes, not necessarily the smallest eligible start classes. We do not assert all marked values ever become prime.

## Exact wheel certificate

Use half-gap coordinates h, so a candidate original integer is n+2h. With n odd, even-valued sites need no test. For each odd prime p, choosing the start n modulo p is equivalent to choosing which one residue of h to cover. That residue must miss every marked site. Therefore the question is a finite covering problem: each p supplies one of its allowed residue masks; their union must contain every unmarked h. This both retains the actual holes and ensures all local phases are realizable together by CRT.

The replay tries both the claimed cutoff and the immediately preceding prime. It may assign a prime that has only one nonempty allowed mask in advance: if it had been assigned a mask covering no holes, replacing that choice by its only helpful one cannot invalidate any marked site. At each search node a still-uncovered site must be assigned to one available prime capable of covering it. If the sum of all per-prime maximum remaining coverage is smaller than the number of holes, the branch is impossible. The positive check independently verifies containment at every position, makes the actual CRT class, and verifies avoidance on all marked positions. This is a named cover certificate, related to [forcing versus merely surviving on a small wheel](https://github.com/eliottcassidy2000/abstract-structures/blob/e51acff6ff215236078ed018d6be555bb15479ec/research/gilbreath-bridge-exact-wheel-phase-fibers.md).

The forms on a certified progression remain admissible for the full prime-tuple conjecture: a prime dividing the CRT modulus divides none of the forms at any parameter, and at every other prime the invertible slope takes the same forbidden classes as the original admissible tape. Hence Dickson's conjecture, if applied to these specific forms, would make the marked values simultaneously prime infinitely often **and** guarantee consecutivity for this class without a separate prime-in-the-holes calculation. This conditional implication is not the [consecutive-prime subset theorem](https://arxiv.org/html/1311.7003v3), which does not force all thirteen named forms. The exact cutoff is for forcing all holes with a wheel, not a lower bound for the prime factors of off-tape sites in every possible realization.

```js
const isprime=n=>n>1&&Array.from({length:Math.floor(Math.sqrt(n))-1},(_,i)=>i+2).every(p=>n%p);
const pop=x=>{let n=0;for(;x;x&=x-1n)n++;return n;};
function cover(U,limit){
 const T=U.map(x=>x/2),n=T.at(-1), H=Array.from({length:n-1},(_,i)=>i+1).filter(x=>!T.includes(x));
 const P=Array.from({length:limit-2},(_,i)=>i+3).filter(isprime),M=P.map(p=>{let S=new Set(T.map(z=>z%p)),A=Array(p).fill(0n);for(let [i,z] of H.entries())if(!S.has(z%p))A[z%p]|=1n<<BigInt(i);return A;});
 let U0=(1n<<BigInt(H.length))-1n,unused=(1<<P.length)-1,seed=[];
 for(let [j,A] of M.entries()){let B=A.flatMap((m,i)=>m?[[i,m]]:[]);if(B.length<=1){unused^=1<<j;if(B.length){U0&=~B[0][1];seed.push([P[j],B[0][0]]);}}}
 const A=H.map((h,i)=>P.flatMap((p,j)=>M[j][h%p]&(1n<<BigInt(i))?[j]:[]));
 let nodes=0,memo=new Set();
 function go(R,b){nodes++;if(R===0n)return [];
  let k=[R,b].join();if(memo.has(k))return null;
  let cap=0;for(let j=0;j<P.length;j++)if(b>>j&1){let t=0;for(let m of M[j])t=Math.max(t,pop(m&R));cap+=t;}if(cap<pop(R))return null;
  let w=null,wi=-1;for(let i=0;i<H.length;i++)if(R>>BigInt(i)&1n){let a=A[i].filter(j=>b>>j&1);
   if(!a.length)return null;if(!w||a.length<w.length){w=a;wi=i;if(w.length===1)break;}}
  w.sort((a,b)=>pop(M[b][H[wi]%P[b]]&R)-pop(M[a][H[wi]%P[a]]&R));
  for(let j of w){let z=H[wi]%P[j],out=go(R&~M[j][z],b^(1<<j));if(out)return [[P[j],z],...out];}
  memo.add(k);return null;
 }
 let w=go(U0,unused);return {w:w&&seed.concat(w),nodes};
}const tapes=[[0,4,12,30,40,46,60,64,72,82,100,106],[0,4,12,30,40,46,52,60,64,72,82,100,106],[0,4,12,30,40,46,54,60,64,72,82,100,106],[0,4,12,30,40,46,52,54,60,64,72,82,100,106],[0,4,12,22,40,46,60,64,72,90,100,106],[0,4,12,22,40,46,54,60,64,72,90,100,106]];const cut=[37,37,37,31,37,31], out=[];
for(let i=0;i<tapes.length;i++){let p=cut[i],pre=p-1;while(!isprime(pre))pre--;
let a=cover(tapes[i],pre), b=cover(tapes[i],p);
if(a.w||!b.w)throw Error("cover cutoff");
const T=tapes[i], W=b.w;
for(let h=0;h<=T.at(-1)/2;h++){let forbidden=W.some(([p,r])=>h%p===r);if(forbidden===T.includes(2*h))throw Error("certificate");}
let n=1n,M=2n;for(let [p,r] of W){let d=BigInt(p),res=BigInt((-2*r%p+p)%p);while(n%d!==res)n+=M;M*=d;}
if(T.some(o=>W.some(([p])=>(n+BigInt(o))%BigInt(p)===0n)))throw Error("CRT");
out.push([i,p,n.toString(),M.toString(),W]);}

```
