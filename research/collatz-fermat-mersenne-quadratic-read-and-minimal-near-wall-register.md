# A shifted square bit at the Fermat separator, and the exact size of the near-wall register

## One Legendre bit recovers the cooling class

On the [twenty-odd 29-inverse repair](https://github.com/eliottcassidy2000/math/blob/b1a5b462b3e101831f4e6f45ea4c896444c6f104/research/collatz-twenty-odd-full-marked-pell-reflection-and-near-wall-fresh-sieve.md), the [first odd separating modulus](https://github.com/eliottcassidy2000/math/blob/917fcd023cdfd66a9aa51b2730cc6a5878432e35/research/collatz-twenty-odd-cooling-branches-first-odd-modulus-65537.md) does not need the whole seed residue. At p=65537, read **whether the seed plus 7 is a nonzero square**. It is square on the two-halving class (7615, 37517), and nonsquare on the three-halving class (18205, 26927). The unshifted character fails. Both conjugate partners give the same answer. There are 8193 translations s for which the strict Legendre sign of n+s separates, allowing either polarity. If zero is grouped with nonsquares, there are 8195 valid translations for the square/non-square bit.

At the [fourteen-odd separator 8191](https://github.com/eliottcassidy2000/math/blob/05f157b4b874a0144884ef3621fdf23ce01f4a0a/research/collatz-fourteen-odd-cooling-first-odd-modulus-8191.md), the unshifted sign is not constant on either full cooling class. There are exactly 60 separating translations on the union of both families, 30 of each polarity. The least absolute shift is +84; it gives nonsquare for two halves. The least absolute shift that works **at both separators** is **−467**, with opposite polarities. The least absolute shift with matching polarity is **+2527**, with square meaning two halves. These are fixed calibrated reads on these named repairs, not a rule on general Collatz seeds.

**Arithmetic correction.** The original Number replay squared the unreduced denominator 3490978705 beyond the exact-integer range. Reduce it before exponentiation; the inverse is 19577, not 27953. Thanks to [the independent BigInt audit](https://github.com/eliottcassidy2000/math/blob/900651295407af7ccaae600691ef85b5993e3151/research/collatz-cooling-characters-65537-and-8191-robust-joint-read.md). The 8193 and 8195 counts, quartic trace, and near-wall register results are unchanged.

The 8193 count has an elliptic-curve expression. For the four seed residues a_i and signs d=(+,+,−,−), restrict t away from the four zeros and add the two product indicators for opposite polarities. This gives
`(p+2+Q−C)/8`,
where Q is the complete character sum of the quartic ∏(t+a_i), and C is the omitted contribution of the four zero arguments to the constant-plus-pairs term. The pair sums are all −1, and ∑_{i<j} d_i d_j=−2. Here Q=13, C=8, so the smooth quartic double cover has trace −14 (two rational points at infinity). This records which part of the translation count comes from a genuine curve and which from the zero convention.

```js
const p=65537,K=20945872230,D=3490978705;
const mod=x=>(x%p+p)%p;
const mul=([x,y],[a,b])=>[mod(x*a+mod(K)*y*b),mod(x*b+y*a)];
function power(a,n){let s=[1,0];for(;n;n=Math.floor(n/2),a=mul(a,a))if(n%2)s=mul(s,a);return s;}
const F=[2040,62268],base=mul([38983,52612],power([4343,38227],494));
const inv=x=>power([mod(x),0],p-2)[0],scale=mod(mod(2**20)*inv(D)),xs=[[],[]],seeds=[[],[]];
for(let k=0;k<8;k++){const X=mul(base,power(F,k))[0],u=mod(scale*mod(4*mod(mod(X*inv(32768))**2)+5)-1);xs[k%2].push(mod(X*X));seeds[k%2].push(u);}
const words=seeds.map(a=>[...new Set(a)].sort((x,y)=>x-y));
const t=new Int8Array(p).fill(-1);t[0]=0;for(let j=1;j<=(p-1)/2;j++)t[j*j%p]=1;
const read=(x,s)=>t[mod(x+s)],out=[],weak=[];
for(let s=0;s<p;s++){const a=words.map(W=>W.map(x=>read(x,s)));if(a.every(b=>b[0]===b[1])&&a[0][0]*a[1][0]===-1)out.push(s);
 if(a.every(b=>(b[0]===1)===(b[1]===1))&&(a[0][0]===1)!==(a[1][0]===1))weak.push(s);}
const record={base,xs:xs.map(a=>[...new Set(a)]),words,chars:words.map(a=>a.map(v=>read(v,0))),closest:out.map(z=>z>p/2?z-p:z).sort((a,b)=>Math.abs(a)-Math.abs(b)).slice(0,12).map(s=>[s,words.map(a=>a.map(v=>read(v,s)))]),strict:out.length,weak:weak.length,weakOnly:weak.filter(x=>!out.includes(x))};
if(inv(D)!==19577||mod(mod(D)*19577)!==1||record.closest[0][0]!==7||base.join()!=="62359,2404"||JSON.stringify(words)!=="[[18205,26927],[7615,37517]]"||out.length!==8193||weak.length!==8195)throw Error("20-odd seed read");
const zA=[7615,37517,18205,26927],sg=[1,1,-1,-1];let Q=0,C=0;
for(let s=0;s<p;s++){
 const y=zA.map(x=>read(x,s)); Q+=y.reduce((a,b)=>a*b,1);
 if(y.includes(0)){C++;for(let i=0;i<4;i++)for(let j=i+1;j<4;j++)C+=sg[i]*sg[j]*y[i]*y[j];}
}
if(Q!==13||C!==8||(p+2+Q-C)/8!==8193)throw Error("curve count");
```

The 14-odd residues below are independently given by the cited Pell replay. Count and shared shift check:
```js
const all=(p,two,three)=>{
 let t=new Int8Array(p).fill(-1);t[0]=0;
 for(let i=1;i<=p/2;i++)t[i*i%p]=1;
 const mod=x=>(x%p+p)%p,C=(s,W)=>W.map(x=>t[mod(x+s)]);
 const f=s=>{let a=C(s,two),b=C(s,three);return [a,b];};
 const sign=s=>{let [a,b]=f(s);return a.every(v=>v===a[0])&&b.every(v=>v===-a[0])&&a[0]!==0?a[0]:0;};
 let p1=0,p0=0,weak=0,ms=[];
 for(let i=0;i<p;i++){let a=sign(i);p1+=a===1;p0+=a===-1;if(a)ms.push(i>p/2?i-p:i);let X=f(i).map(w=>w.map(z=>z===1));if(X.every(x=>x.every(b=>b===x[0]))&&X[0][0]!==X[1][0])++weak;}
 ms.sort((a,b)=>Math.abs(a)-Math.abs(b));
 return {p1,p0,weak,nearest:ms.slice(0,8).map(x=>[x,sign(x)]),base:f(0),ms,sign};
};
const A=all(65537,[7615,37517],[18205,26927]),B=all(8191,[4415,5022,3518,5919],[220,1026,217,1029]);
let winners=[];for(let x=0;x<20000;x++)for(let s of x?[x,-x]:[x])if(A.sign(s)&&B.sign(s))winners.push([s,A.sign(s),B.sign(s)]);
if(A.p1!==4163||A.p0!==4030||B.p1!==30||B.p0!==30||B.weak!==60||B.nearest[0].join()!=='84,-1'||winners[0].join()!=='-467,-1,1'||winners.find(v=>v[1]===v[2]).join()!=='2527,1,1')throw Error('shift census');
```

## The short reverse-residue test is finite, but not a two-state read

Use the [near-wall table](https://github.com/eliottcassidy2000/math/blob/b1a5b462b3e101831f4e6f45ea4c896444c6f104/research/collatz-twenty-odd-full-marked-pell-reflection-and-near-wall-fresh-sieve.md), which applies at a named landing in [n,33n/32], n≥32768. The height-band test is external. To keep this local read correctly as the forward word evolves, update the landing residue r modulo 2187 under E:r↦r/2 or O:r↦(3r+1)/2, and keep the last incoming letter. Only 2916 raw states are needed since last O forces r≡2 mod 3. Because the next O discards a ternary digit, the future beyond the current output depends only on r mod 729; the full current residue is only necessary in the current output.

For exact shortest fresh length ≤12 (output 1,6,9,11 or “none”), the minimal deterministic read has **963 states**. For only yes/no by length 12 it has **942 states**. Refinement by current label and the two labeled transitions reaches its terminal partition at depth 154 in both cases. The lower bound is for this explicitly defined decoder with arbitrary future parity inputs; it is not a lower bound for a particular restricted survivor family. Every finite parity input is compatible with each starting ternary residue via CRT, but it need not keep the integer trajectory near the wall at all marked times. No density of arithmetic joins follows from the state count.

The [actual incoming-edge filter](https://github.com/eliottcassidy2000/math/blob/30f2e79c623c8f31b0bacd58a18d4bfc660561bd/research/hardy-collatz-twenty-odd-eligible-landing-crossover-and-fatal-tail.md) can keep only the trailing-halving parity. That result tracks eligibility, not the precise short reverse read, so it is consistent with the larger register here. The [Pell reflection atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/pell-short-reflection-relations-and-disjoint-dyadic-banks.md) transports the signed chart before taking the seed bit; the [shared-root phase card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/tournament-shared-root-phase-rank.md) keeps one index across all observed coordinates; the [cooling atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/collatz-cooling-square-mark-versus-fresh-incoming-edge.md) keeps the actual final edge before counting short rivals.

```js
const M=2187, I=(M+1)/2, states=M+M/3;
const r=s=>s<M?s:3*(s-M)+2;
const rd=x=>x%81===20?6:[410,524,695].includes(x%729)?9:[167,248,581,1145,1739,1760,1820,1910,1991].includes(x%M)?11:13;
const next=(s,o)=>o?M+(((3*r(s)+1)*I%M)-2)/3:r(s)*I%M;
function minimise(f){
 let a=Array.from({length:states},(_,s)=>f(s<M?r(s)%3===2?1:13:rd(r(s)))),sizes=[new Set(a).size];
 for(;;){let Q=new Map(),b=a.map((v,s)=>{let k=[v,a[next(s,0)],a[next(s,1)]].join();if(!Q.has(k))Q.set(k,Q.size);return Q.get(k)});
 sizes.push(Q.size);if(Q.size===sizes.at(-2))return {sizes,a:b};a=b;
 }}
const exact=minimise(x=>x),binary=minimise(x=>x<13?1:0);
if(exact.sizes.at(-1)!==963||binary.sizes.at(-1)!==942||exact.sizes.length-2!==154||binary.sizes.length-2!==154)throw Error('stable quotient');
```
