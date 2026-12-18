# Cubic-moment Prouhet libraries need exactly 24 marks

The [second-moment 14-mark theorem](https://github.com/eliottcassidy2000/math/blob/821295022002034bb132c66caa8340554adb5ded/research/prouhet-universal-14-mark-sharp-second-moment-switch.md) and [shared-window analysis](https://github.com/eliottcassidy2000/math/blob/3d237ff746fb046f009d04e416ce6efd038bfdb0/research/prouhet-sharp-overlaid-second-moment-window.md) extend more strongly at the next order: for moments through degree **three**, the exact universal mark total is **24**, and among 24-mark libraries the least overlaid window has **31 slots**. There are four width-31 libraries of this size, up to independent template signs and independent translations inside the common window. The corresponding trimmed step pairs are
```
(1,3,4,7),   (1,5,11,13)
(1,6,7,8),   (1,5,11,13)
(1,7,8,9),   (1,5,11,13)
(2,6,8,14),  (1,5,11,13).
```

## General parity lower bound

Write P(z) for the signed polynomial of a binary switch with disjoint equally sized color classes A,B. Preservation of moments through d means (z−1)^(d+1) divides P in Z[z]. Therefore P(−1) is divisible by 2^(d+1). Since P(1)=0, P(−1) equals −2 times the difference in odd-position counts. That difference is divisible by **2^d**, for every switch, with no support bound.

A universal library must have at least one template with nonzero P(−1), otherwise every jump is divisible by b+1 and radix two retains 3. That template has at least 2^d marks on each side, hence at least 2^(d+1) marks in total. A universal library also needs another template for d≥1: if one template sufficed, |P(b)/(b−1)^(d+1)| would be identically 1 on integers b≥2, forcing a constant ±1 and inadmissible binomial coefficients. Every nonzero additional template needs at least d+1 marks on each side, since the first d power sums determine any list of at most d integers by Newton's identities. Thus the universal total is at least
```
2^(d+1) + 2(d+1).
```
For d=3 this is 16+8=24. Equality forces the 16-mark template to have all its eight even positions on one sign and all its eight odd positions on the other. This drastically simplifies the sharp width search.

## Construction and exact width census

Use the product of (1−z^s) over either step list above. Each first template has eight nonzero coefficients, all ±1 after cancellation; the shared second template has sixteen nonzero coefficients, also ±1. Their divided quotients are products of geometric sums [s]_b. Every nontrivial step in a first template is coprime to every nontrivial step (5,11,13) in the second. Thus gcd of the divided jumps is one in every integer radix and the construction attains the lower bound.

For the width lower bound it suffices to check radix two. Enumerate 4-vs-4 disjoint equal-cubic-moment supports and 8-vs-8 even-vs-odd supports in trimmed windows. Through width 30 there is no coprime pair at b=2. At width 31, of the 31 possible small templates and 78 possible parity-split large templates, exactly four pairs have coprime jumps at b=2. They are the four products above, so they are all universal. The scan checks common width only; it is not a disjoint-writable width optimum in degree three.

```js
function gen(n,w){
 const M=new Map, out=[],A=[];function go(j,r,s,t,u,V){if(!r){let k=s+","+t+","+u;const Z=M.get(k)||[];for(const [h,B] of Z)if(!(h&V)&&((h|V)&1)&&((h|V)>>(n-1)&1))out.push([A.slice(),B]);Z.push([V,A.slice()]);M.set(k,Z);return;}
 for(let i=j;i<=n-r;i++){A.push(i);go(i+1,r-1,s+i,t+i*i,u+i*i*i,V|(1<<i));A.pop();}}
 go(0,w,0,0,0,0);return out;
}
function cs(A,k){let out=[];function z(i,m,L,s,t,u){if(!m){out.push([L,[s,t,u].join(",")]);return;}for(let j=i;j+m<=A.length;j++){let a=A[j];z(j+1,m-1,[...L,a],s+a,t+a*a,u+a*a*a);}}z(0,k,[],0,0,0);return out;}
const abs=x=>x<0n?-x:x;
const J=([X,Y])=>abs(X.reduce((s,i)=>s+2n**BigInt(i),0n)-Y.reduce((s,i)=>s+2n**BigInt(i),0n));
function gcd(a,b){while(b)[a,b]=[b,a%b];return a;}
const A=[],B=[],win=[];
for(let L=12;L<=31;L++){
 for(const z of gen(L,4))A.push([L,J(z)]);
 if(L<16)continue;
 const ev=Array.from({length:L},(_,i)=>i).filter(i=>!(i&1));
 const od=Array.from({length:L},(_,i)=>i).filter(i=>i&1);
 const M=new Map();
 for(const [X,k] of cs(ev,8)){if(X[0]!==0)continue;const T=M.get(k)||[];T.push(X);M.set(k,T);}
 for(const [Y,k] of cs(od,8))for(const X of M.get(k)||[])
  if(Math.max(X.at(-1),Y.at(-1))===L-1)B.push([L,J([X,Y])]);
 let n=0;for(const x of A)for(const y of B)if(gcd(x[1],y[1])===1n)n++;
 if(n!==(L===31?4:0))throw Error("degree-three width lower");
}
if(A.length!==31||B.length!==78)throw Error("trimmed scan");
```

## Consequence for higher orders

Starting with the pair (1,3,4,7) and (1,5,11,13), append powers of two larger than the current span to the first, and steps coprime to 2·3·7 larger than the current span to the second. Each new factor doubles its template's marks and keeps all coefficients ±1 or zero; cross-list coprimality remains. This gives 24·2^(d−3)=3·2^d marks for every d≥3, one quarter fewer than two ordinary full supports. Sharpness above d=3 is not claimed. This is an integer switching statement; it does not imply a prime-weighted estimate.

## The mark lower bound is sharp at degrees four and five as well

Take steps (1,2,3,5,7) for the small degree-four switch. Its positive sites are {0,4,8,16,17}, negative sites {1,2,10,14,18}. At degree five take (1,2,3,4,5,7), with positive sites {0,5,6,16,17,22} and negative sites {1,2,10,12,20,21}. For the large template take (1,11,17,19,23) at degree four, and append 61 at degree five. Each respective collection of 32 or 64 subset sums is distinct (directly checked below), all steps are coprime across the two lists, and so the quotient gcd is exact in every radix. The totals attain **42** and **76**, respectively. No slot optimality is claimed for these higher orders.

```js
function product(S){let c=[1];for(const t of S){const q=Array(c.length+t).fill(0);for(let i=0;i<c.length;i++){q[i]+=c[i];q[i+t]-=c[i];}c=q;}return c;}
for(const [S,n] of [[[1,2,3,5,7],10],[[1,2,3,4,5,7],12],[[1,11,17,19,23],32],[[1,11,17,19,23,61],64]]){
 const c=product(S);if(c.filter(Boolean).length!==n||c.some(x=>Math.abs(x)>1))throw Error('higher support');
}
```

## Degree seven attains the same general bound

Use small product steps (1,2,3,5,7,8,11,13), whose cancellations leave exactly 16 marks, all with unit coefficients. Use large steps (1,17,19,41,79,163,331,653), each exceeding the sum of the preceding ones. They leave 256 marks, and each step is coprime to every small-product step. The total **272** attains the general lower bound at d=7. At d=6 the small product (1,2,3,4,5,7,11) leaves 16 marks, and the first seven large steps give 128, so the exact optimum is in {142,144}; it is not determined here.

```js
function marks(S){let p=[1];for(const v of S){const q=Array(p.length+v).fill(0);p.forEach((x,i)=>{q[i]+=x;q[i+v]-=x;});p=q;}if(p.some(x=>Math.abs(x)>1))throw Error('unit marks');return p.filter(Boolean).length;}
if(marks([1,2,3,5,7,8,11,13])!==16||marks([1,2,3,4,5,7,11])!==16||marks([1,17,19,41,79,163,331,653])!==256)throw Error('degree-seven support');
```
