# The 89-cell Zeckendorf triangle as a finite tournament and Gilbreath machine

2026-12-12 · gauss

This extends the [two-tiling binary codec](https://github.com/eliottcassidy2000/math/commit/13d150f71366ba520f219679b2c5f34334455e2c), [Zeckendorf pair readers](https://github.com/eliottcassidy2000/math/commit/d3bd7f7496a5d3392aa85676efea3d27f2771f6e), [the literal Turing machine interfaces](https://github.com/eliottcassidy2000/math/commit/7f6987db0cc31f79d603cfa58488a23d3e5c4b75), [Gilbreath's XOR probes](https://github.com/eliottcassidy2000/math/commit/6fffbe722db8436f33f663019667a524e9a7a4f2), and [the field-to-cyclic Paley filtration](https://github.com/eliottcassidy2000/math/commit/3afb69639be16dded5097a527b74922312549114). The submitted [89-row diagram](https://commons.wikimedia.org/wiki/File:Zeckendorf_representations_89px.svg) supplies the cut.

## 1. The Fibonacci blocks and the two marked tournaments

Use F_0=0, F_1=1. The length-L Zeckendorf words, with weights F_(L+1),...,F_2 from left to right and no adjacent ones, index 0 through F_(L+2)−1 in lexicographic order. The split is exactly 0 Z_(L−1) followed by 10 Z_(L−2). The picture shows that recursion in triangular array form: for the rows starting at F_m and ending at F_(m+1)−1, the leading colored rectangle has width F_m and height F_(m−1), with the smaller residual triangle translated to its right. At 89 the large 55 block is therefore **55 by 34**, not a square and not just a count of cells.

A transparent convention turns any N×N Boolean matrix into two tournaments on the same N+1 named vertices, sharing a marked apex and its entire star. For i<j, the upper bit M_ij points i→j in the first tournament and the lower bit M_ji points i→j in the second. M_ii is the common apex-to-i bit. This is an exact bijection since N²=2·binom(N,2)+N; transpose exchanges the two tournaments. It does not imply that the two are neighbors in an unmarked quotient, nor does every such matrix compress.

If the labels are Zeckendorf words, the two children above cut both triangular tilings into their own children and a rectangular contact block. The two rectangular contacts are independent for a general matrix. A finite-state constraint changes that: the state crossing the cut specifies what information must be carried. For example, a Boolean rule on paired digits computed by a D-state weighted automaton has at most D-dimensional prefix/suffix response space: factor a prefix/suffix table into the D-vectors at the cut and the D responses thereafter. Arbitrary matrices do not have that constraint, as one can assign any binary values to the same tiles.

## 2. A cyclic Fibonacci carry machine: seven carries, nineteen deterministic states

Finite-state Fibonacci addition is classical ([Frougny](https://www.numdam.org/article/ITA_1999__33_1_79_0.pdf)). The specific circuit here compares three synchronous legal L-digit words, least significant weight F_2, and tests a+b≡c mod F_(L+2). For a congruent triple with 0≤a,b,c<F_(L+2), the only possible exact differences a+b−c are zero and F_(L+2). Start with one virtual digit 0 or −1 in that next place, then read the physical words from most significant to least. Exactly one of the two opening choices accepts a valid sum.

Let φ=(1+√5)/2 and ψ=1−φ. Keep the carry z=A+Bφ in Z[φ]. At a physical column with digit difference d=a_i+b_i−c_i, replace (A,B) by (B+d,A+B), the operation z↦φz+d. Remember the previous triple of bits to reject adjacent ones on any tape. The Binet difference says precisely that the final test is **A+2B=0**, because the coefficient of φ in φ²z is A+2B. This proves the arithmetic, including the virtual wrap.

The state set is genuinely bounded. Along any reading |z(ψ)|≤2/(1−|ψ|)=2φ², as the opening carry is 0 or −1 and |d|≤2. An accepting terminal has φ²z(φ)=ψ²z(ψ), so |z(φ)|≤2/φ² there. Running the recurrence backwards along a successful reading gives |z(φ)|≤2φ at every prefix. These inequalities imply |B|<4 and |A|<5 using the two embeddings. Hence it suffices to start from the finite integer box [−8,8]². Trimming to accessible and coaccessible states gives 22 marked carry states on exactly seven distinct (A,B) pairs, with the digit guard included. Subset construction from the two opening choices gives 25 reachable deterministic states. Exact final-state partition refinement gives **19** states in the minimal complete deterministic automaton for this three-tape language, with invalid words rejected. The replay proves all three counts, not a minimization claim for Fibonacci addition in a different digit convention.

Given a fixed digit-automatic sign word f(x), run two copies of its output-state machine alongside this carry. For a given legal shift b, sum over the free x and y=x+b digits with the product of the two output signs. This computes the *exact cyclic autocorrelation* in O(L) bounded-dimension transfer steps; integer bit costs are separate. For a fixed finite space-time window of a binary local machine, read the translated input windows similarly and then apply the machine's finite truth table. This does not give a bounded-state substitute for an unbounded-time Turing machine.

The lonely-runner threshold matrix has the same typing: rows are speeds, columns are times, and M_vt is the bit [distance(vt/N,Z)≥δ]. Compose the carry reader for fixed integer multiples and compare legal words lexicographically to implement the modular threshold. Then take the conjunction on one **shared time column**, not the pairwise Gram counts. On the 7-grid, at δ=1/4, speeds 1,2,3 permit respectively {2,3,4,5}, {1,2,5,6}, {1,3,4,6}; every pair intersects, but the common intersection is empty. The continuous time 1/4 works. Thus the matrix-to-tournament rebasing preserves the finite constraints, not an unmarked pairwise substitute or a continuous lonely-runner proof.

## 3. The 89→−11 calculation and the exact multiplier-bank obstruction

Set f_L(x)=(−1)^(number of ones in the Zeckendorf word). On the two child blocks its signed word obeys W_L = W_(L−1) concatenated with −W_(L−2), with W_0=(+1) and W_1=(+1,−1). Let l_L be its last sign, and J_L its sum over adjacent products without the wrap. Then l_L=−l_(L−2), and
    J_L=J_(L−1)+J_(L−2)−l_(L−1),    C_L(1)=J_L+l_L.
Here C_L is cyclic autocorrelation. In closed form
    J_L = (F_(L+1)−3F_L)/5 + p_L,
where p_L repeats (−1,−3,1,3)/5. In the submitted L=9 diagram, the word has 89 entries and total sign −1, while C_9(1)=**−11**. This is a literal correlation, not an inference from 89≡−11 mod 100.

Gilbreath absolute differences on binary inputs are XOR, exactly. If S is cyclic shift, the r-step rule is (I+S)^r over F₂, with the binomial support factoring into the positions of the binary ones of r. In particular a row of height 2^j has sign imbalance C_L(2^j). At 89 the first row has **39 zeros and 50 ones**. Since 2 has order eleven modulo 89, the power-of-two height imbalances repeat exactly the eleven-term nonconstant word
    −11,−7,5,−15,−11,5,1,13,9,1,−3.
The parity reduction applies also to integer differences, but the magnitude assertion in Gilbreath's conjecture for primes does not follow from it. The binary Fibonacci source is a control, not a replacement for the prime-gap source.

To compare with the three-copy Paley charts at 27, ask for a bank of nonnegative integer multiplicities of cyclic multiplier images of this particular 89-word, with constant autocorrelation on nonzero shifts. Prime 89 has 44 unit classes modulo sign, generated by 3. Its balanced word has mean correlation −1 on nonzero shifts. Write c_j=C_9(3^j)+1 on the 44 classes. A flat bank must annihilate c by cyclic convolution. Exact polynomial Euclidean division modulo 19 gives gcd(Σ c_j X^j,X^44−1)=X−1. The same holds over Q: a monic common divisor in Z[X] remains monic after reduction, and the zero at 1 follows from total sign −1. Therefore the only annihilating bank vectors are constant on the 44 multiplier classes. **All 44 classes are required**, even allowing arbitrary multiplicities rather than only subgroup averages. One each attains it. Shifted copies or global sign complements cannot improve this correlation bound because either leaves a copy's autocorrelation unchanged.

This is an example where the binary matrix, the recursive tiling, and the automaton are equivalent coordinate systems for the data actually retained, but the finite-field and Fibonacci sources have very different costs when we ask them to flatten that data.

## Replay (Node.js)
```js
'use strict';
const check=(x,m)=>{if(!x)throw Error(m)};
const key=(a,b,p)=>[a,b,p].join(), raw=[];
for(let a=-8;a<=8;a++)for(let b=-8;b<=8;b++)for(let p=0;p<8;p++)raw.push(key(a,b,p));
const U=new Set(raw),Q=new Map(),R=new Map(raw.map(x=>[x,[]]));
const ends=x=>{const [a,b]=x.split(',').map(Number);return a+2*b===0};
for(const x of raw){const [a,b,p]=x.split(',').map(Number);
 const v=Array.from({length:8},(_,c)=>{
  if(p&c)return null;
  const y=key(b+(c&1)+(c>>1&1)-(c>>2&1),a+b,c);
  if(!U.has(y))return null;
  R.get(y).push(x);return y;
 });Q.set(x,v);
}
function visit(L,get){
 const S=new Set(L);
 for(let i=0;i<L.length;i++)for(const y of get(L[i]))if(y!==null&&!S.has(y)){S.add(y);L.push(y)}
 return S;
}
const A=visit(['-1,0,0','0,0,0'],x=>Q.get(x)), B=visit(raw.filter(ends),x=>R.get(x));
const state=new Set([...A].filter(x=>B.has(x)));
check(state.size===22&&new Set([...state].map(x=>x.split(',').slice(0,2).join())).size===7,'trim');
const subset=['-1,0,0;0,0,0'], num=new Map([[subset[0],0]]),T=[],final=[];
for(let i=0;i<subset.length;i++){
 const S=subset[i]?subset[i].split(';'):[];
 final[i]=S.some(ends);
 T[i]=Array.from({length:8},(_,c)=>{
  const y=[...new Set(S.map(x=>Q.get(x)[c]).filter(x=>state.has(x)))].sort().join(';');
  if(!num.has(y)){num.set(y,subset.length);subset.push(y);}
  return num.get(y);
 });
}
let g=final.map(Number);
for(;;){const M=new Map(),h=T.map((r,i)=>{
 const v=[+final[i],...r.map(z=>g[z])].join();
 if(!M.has(v))M.set(v,M.size);return M.get(v);
});if(h.every((v,i)=>v===g[i]))break;g=h}
check(subset.length===25&&new Set(g).size===19,'DFA minimum');
const W=[[1],[1,-1]], fib=[1,2];
for(let l=2;l<=10;l++){W[l]=[...W[l-1],...W[l-2].map(s=>-s)];fib.push(fib[l-1]+fib[l-2]);}
function digits(x,L){let a=0;for(let j=L-1;j>=0;j--)if(x>=fib[j]){x-=fib[j];a|=1<<j;}return a}
function corr(L,d){
 const b=digits(d,L),v=new Map([['0,0,0',1],['-1,0,0',1]]);
 let z=v;
 for(let i=L-1;i>=0;i--){
  const y=new Map(),q=b>>i&1;
  for(const [s,c] of z)for(const a of [0,1])for(const e of [0,1]){
   const t=Q.get(s)[a+2*q+4*e];if(!state.has(t))continue;
   y.set(t,(y.get(t)||0)+c*(-1)**(a+e));
  }
  z=y;
 }
 return [...z].reduce((s,[t,c])=>s+(ends(t)?c:0),0);
}
let corrTests=0,dfaTests=0;
for(let L=1;L<=10;L++){
 const f=W[L],n=f.length;
 for(let b=0;b<n;b++){
  check(corr(L,b)===f.reduce((s,x,i)=>s+x*f[(i+b)%n],0),'correlation');corrTests++;
 }
 if(L<=7)for(let a=0;a<n;a++)for(let b=0;b<n;b++)for(let c=0;c<n;c++){
  let y=0;const p=digits(a,L),q=digits(b,L),r=digits(c,L);
  for(let i=L-1;i>=0;i--)y=T[y][(p>>i&1)+2*(q>>i&1)+4*(r>>i&1)];
  check(final[y]===((a+b)%n===c),'modular addition');dfaTests++;
 }
}
const f=W[9],N=89,C=Array.from({length:N},(_,k)=>f.reduce((s,x,i)=>s+x*f[(i+k)%N],0));
check(C[1]===-11&&f.reduce((a,b)=>a+b,0)===-1,'89');
let h=1,r=[];for(let j=0;j<11;j++){r.push(C[h]);h=h*2%N;}
check(h===1&&r.join()==='-11,-7,5,-15,-11,5,1,13,9,1,-3','dyadic rows');
let v=1,c=[],used=new Set();for(let j=0;j<44;j++){used.add(Math.min(v,N-v));c.push(C[v]+1);v=v*3%N;}check(v===88&&used.size===44,'generator check');
const p=19,m=x=>(x%p+p)%p;
const inv=x=>{for(let i=1;i<p;i++)if(m(i*x)===1)return i;throw Error('inverse')};
function trim(a){while(a.length&&a.at(-1)===0)a.pop();return a}
let A0=trim(c.map(m)), B0=Array(45).fill(0);B0[0]=p-1;B0[44]=1;
while(A0.length){const v=inv(A0.at(-1));while(B0.length>=A0.length){
 const d=m(B0.at(-1)*v),k=B0.length-A0.length;
 for(let i=0;i<A0.length;i++)B0[i+k]=m(B0[i+k]-d*A0[i]);
 trim(B0);
}[B0,A0]=[A0,B0]}
check(B0.map(x=>m(x*inv(B0.at(-1)))).join()==='18,1','44-class obstruction');
console.log({dfa:19,corrTests,dfaTests,gcd:B0.map(x=>m(x*inv(B0.at(-1)))),dyadic:r});
```
