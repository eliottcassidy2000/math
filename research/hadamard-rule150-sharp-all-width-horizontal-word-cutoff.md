# Sharp first-birth horizon for every Rule 150 singleton width

The [first-birth decoder](https://github.com/eliottcassidy2000/math/blob/941db85f0b008ee334a4fabaad3629a3303e000a/research/rule150-singleton-first-birth-of-any-spatial-word.md) treats each word, and the [all-width inventory](https://github.com/eliottcassidy2000/abstract-structures/blob/256d0cca2e969688767fa5a82c69e1b5cc00a55f/abstract-concepts/rule150-singleton-all-width-spatial-word-inventory.md) counts them. Here is the closed sharp time for the last first sighting among all words of any fixed width n. The same release clock yields the number of rules matching the orbit at every intermediate update.

For n=1,2,3,4 the final birth rows are 0,1,2,3. For every power of two M≥4 and M+1≤n≤2M the answer is
```
n=M+1       : 3M/2−1
n=M+2       : 2M−1
M+3≤n≤2M    : 3M−1.
```
In particular the last birth for all widths 19 through 32 is row 47. A radius-r truth table with 2r+1 inputs can be compared sharply against the Rule 150 singleton by one update after this horizon, since flipping one last-born entry achieves equality.

## The two clocks

Write P_t=(1+z+z²)^t over F₂, padded by zeros, and p_i=[z^i]P_t. The even-time child interleaves zeros; the odd-time child has entries p_i+p_(i−1), p_i in consecutive pairs. With m=floor(n/2), a=ceil(n/2), b=m+1 and c=a+1, the four injective chart source lengths are m,a (even) and b,c (odd). Let L(n) be the latest first birth of the three nonzero 3-periodic width-n templates, and let K(n) be latest first birth outside these templates, zero, and the two endpoint singletons. Then H(n)=max(K(n),L(n)) for n≥3. For n≥6,
```
K(n)=max(2H(a), 2K(c)+1).
```
Here is why the latest decoded births really survive. The opposite odd charts share exactly words obeying the period-three recursion w_(i−1)+w_i+w_(i+1)=0. An odd image is such a word iff its decoded source obeys the same periodic template. An overlap with zero insertion can only be a boundary singleton or zero at n≥6. In detail, when the direct positions of the odd chart are the only possibly nonzero values, zero derivative entries force all source symbols equal; the nonzero case needs four consecutive parent ones, impossible since three is the maximal solid run. Otherwise only the one or two derivative endpoints can be nonzero. For a two-end overlap (n=2m+1) the even and odd decoders require two consecutive-one gaps of m and m+1 in their distinct parents. Any nonunit consecutive-one gap is even: in an even row this is immediate; in an odd row a run of the parent begins in 11, continues on the odd sites, and ends in the first derivative position beyond it, so gaps between runs are between even sites. One of m,m+1 is odd and exceeds 1 when n≥7. This rules out the two-end overlap. Thus a nonexceptional word has a unique chart. The excluded endpoint sources have first birth zero; each nonexcluded odd-source template is nonexceptional in the child. Both H and K are nondecreasing on the widths in use (extend a witnessing word; its nonperiodic defect or interior nonzero location persists). The longest source in each chart family therefore gives the displayed exact maximum.

For period-three templates, use phase p∈{0,1,2} with a zero at i+p≡0 mod 3. For n≥4 the word contains adjacent ones and only the odd charts apply. Its birth time M_p(n) obeys
```
M_p(n)=1+2 min( M_(−p)(b), M_(1−p)(c) ), phase indices mod 3.
```
The first decoder samples positions 0,2,...; the second samples 1,3,... and starts one parent cell before the first such sample. At n=3 the three clocks are (1,1,2); directly n=4 gives (3,3,3), n=5 gives (3,5,3), n=6 gives (7,7,7). For each dyadic M≥4, all three clocks equal M−1 at n=M. At n=M+1 two remain M−1 and the third is 3M/2−1. At n=M+2 through 2M all equal 2M−1. Inductively at the dyadic endpoint both parent widths are M/2+1, but the two parent phase labels differ, so they cannot both select its sole expensive phase. At n=M+1, the shorter parent sees the exceptional three-phase vector and the longer parent is already at the higher uniform clock. Beyond that point the two parents are in the constant region, or one is at its one-phase exception; the other prevents increasing the minimum. This proves the phase assertion. Substitution in the K recurrence gives K=3M/2−1 on the first two widths of the displayed interval and K=3M−1 on the rest. The direct base K(4)=2, K(5)=5, K(6)=5 covers the transition. Taking the maximum with L yields H.

## Every intermediate survivor count

Let G(n,T) count all width-n words found by row T inclusive. The four shorter chart counts use u=floor(T/2) for the even two and v=floor((T−1)/2) for the odd two. For n≥6,T≥1 their sum overcounts **5+j** entries. Zero is present in all four charts; each boundary singleton is present in two; and j is the number of nonzero 3-periodic templates whose two decoder births _both_ lie at or before v. At T=0, G(n,0)=n+1. At n≤5, the first-birth base tables come from the finitely many rows through row 5. Thus exactly G(2r+1,U−1) entries are fixed at update U≥1, and the remaining bits can be filled independently. These are moving-window tests on a public finite seed, not results about the stationary Rule 30 prizes.

## Replay

```js
function counts150(N,T){let v=Array.from({length:N+1},()=>new Map()),p=1n;for(let t=0;t<=T;t++){for(let n=1;n<=N;n++){
 let q=p<<BigInt(n),m=(1n<<BigInt(n))-1n, S=v[n];for(let j=0;j<2*t+2*n;j++,q>>=1n){let z=q&m;if(!S.has(z))S.set(z,t)}
}p^=(p<<1n)^(p<<2n)}return v}
const c=counts150(64,255);
for(let n=5;n<=64;n++){
 let M=4;while(2*M<n)M*=2;
 let expected=n===M+1?3*M/2-1:n===M+2?2*M-1:3*M-1;
 if(Math.max(...c[n].values())!==expected)throw Error(n);
}
```

The phase-indexed intermediate census also agrees in every rectangle 1≤n≤40, 0≤T≤128:

```js
const mod=x=>(x+6)%3;
function phase(n,p,M=new Map()){
 const k=n+":"+p;if(M.has(k))return M.get(k);if(n===3)return [1,1,2][p];
 const m=Math.floor(n/2),a=n-m;
 const x=1+2*Math.min(phase(m+1,mod(-p),M),phase(a+1,mod(1-p),M));M.set(k,x);return x;
}
function census150(nmax=40,tmax=128){
 let S=Array.from({length:nmax+1},()=>new Set()), small=Array.from({length:6},()=>[]),memo=new Map(),q=1n;
 function G(n,t){
  if(t===0)return n+1;if(n<=5)return small[n][Math.min(t,5)];const k=n+":"+t;if(memo.has(k))return memo.get(k);
  const m=n>>1,a=n-m, b=m+1,c=a+1,u=t>>1,v=(t-1)>>1;
  let j=0;for(let p=0;p<3;p++)if(v>=Math.max(phase(b,mod(-p)),phase(c,mod(1-p))))j++;
  let z=G(m,u)+G(a,u)+G(b,v)+G(c,v)-5-j;memo.set(k,z);return z;
 }
 for(let t=0;t<=tmax;t++){
  for(let n=1;n<=nmax;n++){let w=q<<BigInt(n),mask=(1n<<BigInt(n))-1n;for(let i=0;i<2*t+2*n;i++,w>>=1n)S[n].add(w&mask);}
  if(t<=5)for(let n=1;n<=5;n++)small[n].push(S[n].size);
  for(let n=1;n<=nmax;n++)if(G(n,t)!==S[n].size)throw Error([n,t,G(n,t),S[n].size]);
  q^=(q<<1n)^(q<<2n);
 }
 return true;
}
if(!census150())throw Error('census');
```
