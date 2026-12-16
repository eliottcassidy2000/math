# Full-only wheel heights with both width-eight first hits enforced

**FINITE-EXACT**, synthetic gap tapes. Inherit the [first-hit rule](https://github.com/eliottcassidy2000/math/blob/20881af7cd8963630150a9b01d18cf24f0ce8e5d/research/gilbreath-mixed-pascal-mask-common-first-hit-admissible.md) and the [full-only first obstruction primes](https://github.com/eliottcassidy2000/math/blob/6f5fc78e820c79fe201b8f0a9df14c4c4f86ad05/research/gilbreath-width8-full-only-wheel-helly-and-sharp-triple.md). The atlas's [two-wheel compactness card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-marked-prime-comparisons/two-wheel-hole-domino-compactness.md) suggests keeping both local restrictions inside the height search, not repairing them after a modular solution is found.

Use a shared alternating first block of four (C+K,C) pairs, then eight copies of F=C+5K; each alternative is eight copies of G=C+tK. Both depth-eight first hits must strictly exceed their respective block's starting mark. They are exactly F>2(C+K), i.e. C<3K, and G>2F: the left-edge values at depth eight are 4K and G−F respectively. Before depth eight the alternating left edge gives K at depth one and then zero, and the full left edge gives zero. In particular the previously reported C=580,K=10 witness of height 10,080, and the corresponding search without C<3K, give the *second-hit-only* optimum at 13, not a both-hit result. The modular first obstruction primes do not change; ratios can be lifted into 0<C<3K by taking K large, then taking the third letters large.

| Arity | Smallest obstruction prime | Sharp height at that prime | Sharp height across all primes |
| --- | --- | --- | --- |
| 3 | 13 | 34,230 | 16,170 (17 or 19) |
| 4 | 17 | 46,200 | 30,030 (23 or 31) |

At the first prime 17, the unique four-arm optimum is C=1120,K=490, t=(14,59,86,92), marks (7980,30030,43260,46200). Its four omission masks in absolute offset coordinates are 66054, 66178, 84628, 16518 (bit j names residue j). Over all primes, the two four-arm optima are C=K=770 with t=(26,32,35,38) at 23 and C=980,K=350 with t=(23,29,50,83) at 31. The cheapest three-arm family can use C=10,K=40 and t=(26,257,404), failing at both 17 and 19. At 13 the three optimal triples all have C=980,K=350 and letters 23 and 95, with third choice 29, 50 or 89.

### Finite bounds and proof of exhaustion

Every proper subfamily must be admissible. The middle progression of nine offsets forces 210|F; modulo 5 that implies C=0, and unless 5|K the first block's five period endpoints cover every residue. Both C,K are even, so 10|K. Modulo 3 the legal full-mask convention gives C≡K≠0 and t≡2. The two first hits and positivity now give F/8<K<F/5 and t>5+F/K. At the target prime K is nonzero, since otherwise all alternatives would add the same residues. A proper subfamily has at most 17+8(n−1) addresses, and the full union at most 17+8n, so larger primes need no tests. The search keeps the intersection for each eventual leave-one-out subfamily; an intermediate empty intersection in a proper subfamily cannot be repaired by adding rows. Results can fail at more than one prime, as the three-arm example does.

### Exact replay (JavaScript)

```js
function sharp(p0,n,H,gate=true){
const P=[2,3,5,7,11,13,17,19,23,29,31,37,41,43,47].filter(p=>p<=17+8*(n-1)||p===p0);const I=P.indexOf(p0);
const tables=P.map(p=>{let a=Array.from({length:p},(_,i)=>1n<<BigInt(i)),m=a.map((_,x)=>a.map((_,f)=>{let w=0n;for(let j=1;j<=8;j++)w|=a[(x+j*f)%p];return w;}));return {p,a,m,all:(1n<<BigInt(p))-1n};});
let best=H,out=[],prefix=0,eligible=0;
for(let F=210;2*F<best;F+=210)for(let K=gate?10*(Math.floor(F/80)+1):10;5*K<F;K+=10){
 const C=F-5*K;if(K%3===0||C%3!==K%3||K%p0===0)continue;
 const B=tables.map(({p,a,all,m})=>{let x=0,w=1n;for(let j=0;j<16;j++){x=(x+(j<8?C+(j&1?0:K):F))%p;w|=a[x];}return {p,h:all^w,m:m[x]};});
 if(B.some(x=>!x.h))continue;prefix++;
 let A=[];
 for(let t=6+Math.floor(F/K);F+(t-5)*K<=best;t++)if(t%3===2){let G=C+t*K;let q=B.map(({p,h,m})=>h&~m[G%p]);if(q.every(Boolean))A.push([t,G,q]);}
 if(A.length<n)continue;eligible++;
 let L=[];function dfs(pos,full,leave){
 if(L.length===n){const gap=A[L.at(-1)][1];if(gap<best){best=gap;out=[];}out.push([C,K,F,L.map(i=>A[i][0]),L.map(i=>A[i][1]),L.map(i=>String(A[i][2][I]))]);return;}
 for(let i=pos;i<=A.length-(n-L.length)&&A[i][1]<=best;i++){
  let q=A[i][2],nx=full.map((w,x)=>w&q[x]);
  if(L.length===n-1?nx[I]!==0n:nx.some(w=>!w))continue;
  let ol=leave.map(v=>v.map((w,x)=>w&q[x]));if(ol.some(v=>v.some(w=>!w)))continue;
  L.push(i);dfs(i+1,nx,[...ol,full]);L.pop();
 }
 }
 dfs(0,B.map(x=>x.h),[]);
}
return {best,out,prefix,eligible};
}
// The designated obstruction prime can exceed the proper-subfamily ceiling.
// Include it explicitly in the wheel list; if it does, verifying proper
// subfamilies there is redundant but harmless.
const A=sharp(13,3,34230),B=sharp(17,4,46200),L=sharp(13,3,10080,false);
if(String([A.best,A.out.length,B.best,B.out.length,L.best,L.out.length])
   !=="34230,3,46200,1,10080,1")throw Error("fixed-prime heights");
for(const [n,H,W] of [[3,16170,"17:2,19:3"],[4,30030,"23:1,31:1"]]){
 const ps=[11,13,17,19,23,29,31,37,41,43,47].filter(p=>p<=17+8*n);
 const found=[];
 for(const p of ps) {
   const r=sharp(p,n,H);
   if(r.out.length){if(r.best!==H)throw Error("smaller");found.push(p+":"+r.out.length);}
 }
 if(found.join()!==W)throw Error(found);
}
```
