# Rank trigram wheel phases by the extra primes they can forbid

For the [span-116 and span-176 extremal trigram aliases](https://github.com/eliottcassidy2000/math/blob/ae3c32f6f833097cc12b172858e8cfc5af6f2102/research/ramanujan-gilbreath-width-ten-trigram-sharp-span-and-separation.md), record every positive even interior offset that is **not** one of the eleven required prime sites. Odd offsets are already composite at sufficiently large odd starts. An admissible start phase through 19 determines which extra sites are already composite, but says nothing about whether the other extras are prime.

| Word or shared pair | Allowed start classes mod 9,699,690 | Minimum unguarded extras | Number of classes attaining it |
|---|---:|---:|---:|
| A₁₈ alone | 1,920 | 10 of 48 | 31 |
| B₁₈ alone | 1,200 | 9 of 48 | 1 |
| A₃₃ and B₃₃, same start phase | 588 | 18 each of 78 | 2 |

For A₁₈ the earlier near-hit at 4,765,372,877 had three extras, offsets **20,56,72**. The start phase **5,414,597** forbids all three while attaining the minimum of ten unguarded offsets: 13 forbids 20 and 72, and 17 forbids 56. In all, 152 phases forbid the three, but only this one also attains ten. B₁₈'s unique top phase is **3,951,917**. The two best shared phases for span 176 are **1,322,597 and 8,376,917**. The [previous fixed shared phase](https://github.com/eliottcassidy2000/math/blob/8fc4a647bc9a6072b37f014058d8eb3f73bdfdac/research/gilbreath-sharp-common-trigram-fixed-wheel-rejected-through-29-trillion.md) left 22 extras in each word rather than 18.

## Exact extra-guard price

For a fixed allowed start, a new prime p can guard any one residue group of remaining offsets modulo p, provided that group contains no required site. At primes exceeding the full span the group is a singleton; sufficiently many such fresh primes are always available. Thus enumerate only groups of size at least two at the finitely many primes up to the span and choose at most one per prime. For chosen groups G_j, the saving over singleton guards is |∪G_j|−number of groups. If a group's new contribution is at most one it can be omitted without decreasing the best saving; this is the exact set-cover calculation, not an independence estimate.

Across the entire through-19 wheel, seven new primes is optimal for each span-116 word separately (six old phases attain the minimum for A₁₈, twelve for B₁₈). If A₁₈ must also guard the three known extras *already in the old wheel*, the phase 5,414,597 is the unique one with this optimal seven-prime price. For example its new primes 29,31,37 can guard the pairs (44,102), (24,86), (30,104), leaving four singleton guards.

For span 176, an extra offset of either word that is *required by the other word* is never guardable at a prime where starts still share a residue. These four directed offsets are 80 and 84 in A₃₃, 26 and 96 in B₃₃. If a guard prime is allowed to split the starts, this limitation does not apply. At phase 1,322,597 the remaining common extras consist of 16 distinct optional offsets, and ten more **shared** guard primes are necessary and sufficient to forbid those 16. Over all 588 old phases the minimum remains ten, attained by nine phases. The other top-scoring phase 8,376,917 needs eleven shared primes for those optional extras: simply counting the uncovered offsets does not tell how many new primes are needed.

## Retest the best phases against actual primes

Sieve the first 3,000,000 starts in each named progression (about 29.099 trillion), for A₁₈ at 5,414,597, B₁₈ at 3,951,917, and both span-176 words at each shared maximum. No consecutive-prime window occurs. One all-required-prime near-hit survives: B₃₃ starts at **1,815,091,967,237** with two extras, at offsets **86 and 96**. The second is precisely a shared-wheel-locked offset. Exact trial division certifies every required prime and precisely the two extra primes at that near-hit. The search uses a small-prime sieve and strong probable-prime rejections, and trial division for full tuples that pass; it does not use a probable-prime acceptance as a witness. The six residual candidate counts before those rejections, in the order just listed (A then B at each shared phase), are 21,20,40,35,42,33. These are six progressions, not all wheel starts through that height.

This repairs a practical search filter, not the [conditionally realized trigram alias](https://github.com/eliottcassidy2000/math/blob/07537d57e0212366d3b74de95970f5d6ea633a47/research/littlewood-gilbreath-trigram-alias-common-all-prime-wheel.md) or Gilbreath's conjecture. As in the [right-edge first-hit atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/fold-right-edge-preimages-and-addressed-bit-audits.md), being able to reconstruct a few required observations is not equivalent to certifying the omitted addresses. The prime-cover test keeps that missing information explicit.

## Cover replay
```js
const P=[2,3,5,7,11,13,17,19],D=a=>{let t=0;return [0,...a.map(x=>t+=2*x)]};
const A=b=>D([1,2,4,6,b,2,4,b,2,1]), B=b=>D([1,2,4,b,2,4,6,b,2,1]);
function profile(sets,required=sets.flat()){
 const E=sets.map(a=>Array.from({length:a.at(-1)/2-1},(_,i)=>2+2*i).filter(i=>!a.includes(i)));
 let M=1,R=[0];
 for(const p of P){let b=new Set(required.map(t=>(p-t%p)%p)),S=[];for(const x of R)for(let j=0;j<p;j++){let v=x+j*M;if(!b.has(v%p))S.push(v);}M*=p;R=S;}
 const stats=[],hist={},pareto={},miss=[],best=[];
 for(const r of R){
  const left=E.map(a=>a.filter(t=>P.every(p=>(r+t)%p!==0)));let c=left.map(a=>a.length),s=c.reduce((x,y)=>x+y);
  hist[s]=(hist[s]??0)+1;const k=c.join();pareto[k]=(pareto[k]??0)+1;
  stats.push({r,c,s,left});
 }
 stats.sort((a,b)=>a.s-b.s||a.r-b.r);
 const nd=Object.keys(pareto).map(k=>k.split(",").map(Number)).filter(c=>!stats.some(a=>a.c.every((x,i)=>x<=c[i])&&a.c.some((x,i)=>x<c[i])));
 return {M,N:R.length,E,stats,hist,nd};
}function guards(E,O){
 let F=[...new Set(E.flat())],locked=F.filter(x=>O.includes(x)),V=F.filter(x=>!O.includes(x)),p=x=>{for(let j=2;j*j<=x;j++)if(x%j===0)return false;return true;},opt=[];
 for(let q=23;q<=Math.max(...O);q+=2)if(p(q)){let bans=new Set(O.map(x=>x%q)),rows=new Map;for(let i=0;i<V.length;i++)if(!bans.has(V[i]%q)){let a=V[i]%q;rows.set(a,(rows.get(a)??0n)|(1n<<BigInt(i)));}let R=[...rows].filter(x=>pop(x[1])>1);if(R.length)opt.push([q,R]);}
 let best=0,plan=[];
 function pop(x){let n=0;while(x){x&=x-1n;n++;}return n;}
 function go(i,m,ch){
  let gain=pop(m)-ch.length;
  if(gain>best){best=gain;plan=ch.slice();}
  if(i===opt.length)return;
  go(i+1,m,ch);
  for(const [r,q] of opt[i][1])if(pop(q&~m)>1){ch.push([opt[i][0],r]);go(i+1,m|q,ch);ch.pop();}
 }
 go(0,0n,[]);return [V.length-best,plan,locked];
}
const p=profile([A(18)]),q=profile([B(18)]),v=profile([A(33),B(33)]);
if(String([p.N,q.N,v.N])!=="1920,1200,588"||
   String([p.stats[0].s,q.stats[0].s,v.stats[0].s])!=="10,9,36")
 throw Error("wheel census");
const focus=p.stats.filter(s=>[20,56,72].every(x=>!s.left[0].includes(x)));
if(focus.length!==152||focus[0].r!==5414597)throw Error("near-hit offsets");
if(String(v.stats.filter(s=>s.s===36).map(x=>x.r))!=="1322597,8376917")throw Error("shared maxima");
function check(stats,required,n,expected){
 let ans=[],min=Infinity;
 for(const s of stats){const [v]=guards(s.left,required);if(v<min){min=v;ans=[];}if(v===min)ans.push(s.r);}
 if(min!==n||ans.length!==expected)throw Error("extra-cover minimum");
 return ans;
}
check(p.stats,A(18),7,6);
if(String(check(focus,A(18),7,1))!=="5414597")throw Error("focused guard");
check(q.stats,B(18),7,12);
check(v.stats,[...new Set([...A(33),...B(33)])],10,9);

```

## Six finite prime searches
```js
function testPrime(x){
 let N=BigInt(x);
 for(const p of [2n,3n,5n,7n,11n,13n,17n,19n,23n,29n,31n,37n]){if(N%p===0n)return N===p;}
 if(N<2n)return false;
 let d=N-1n,s=0;
 while(!(d&1n)){d>>=1n;s++;}
 function pow(a,e){let u=1n;for(;e;e>>=1n,a=a*a%N)if(e&1n)u=u*a%N;return u;}
 outer:for(const b of [2n,325n,9375n,28178n,450775n,9780504n,1795265022n]){
  let a=b%N;if(a===0n)continue;let z=pow(a,d);
  if(z===1n||z===N-1n)continue;
  for(let i=1;i<s;i++){z=z*z%N;if(z===N-1n)continue outer;}
  return false;
 }
 return true;
}
function checkExact(n){if(n<2)return false;if(n%2===0)return n===2;for(let p=3;p*p<=n;p+=2)if(n%p===0)return false;return true;}
const ps=[];for(let n=23;n<=8191;n+=2)if(checkExact(n))ps.push(n);
const M=9699690;
function scan(O,r,N=3000000){
 const V=new Set(O), F=[];
 for(let t=2;t<O.at(-1);t+=2)if(!V.has(t))F.push(t);
 function inverse(a,p){let x=1,e=p-2;a%=p;for(;e;e>>=1,a=a*a%p)if(e&1)x=x*a%p;return x;}
 const X=ps.map(p=>{const v=inverse(M,p);return [p,[...new Set(O.map(t=>(p-(r+t)%p)*v%p))]];});
 let tests=0,near=[],wins=[];
 function look(j,small=false){
  const n=r+M*j;
  if(!(small?O.every(t=>checkExact(n+t)):O.every(t=>testPrime(n+t))))return;
  if(!O.every(t=>checkExact(n+t)))return;
  const extra=F.filter(t=>checkExact(n+t));
  near.push([n,extra]);if(!extra.length)wins.push(n);
 }
 for(let j=0;j<N&&r+M*j<=8191;j++)look(j,true);
 for(let j=r>8191?0:1;j<N;){
  let len=Math.min(N-j,1000000),B=new Uint8Array(len);
  for(const [p,S] of X)for(const t of S)for(let v=(t-j%p+p)%p;v<len;v+=p)B[v]=1;
  for(let i=0;i<len;i++)if(!B[i]){tests++;look(j+i);}
  j+=len;
 }
 return {r,N,tests,near,wins};
}

for(const [O,r] of [[A(18),5414597],[B(18),3951917],[A(33),1322597],[B(33),1322597],[A(33),8376917],[B(33),8376917]])
 console.log(scan(O,r));
```
