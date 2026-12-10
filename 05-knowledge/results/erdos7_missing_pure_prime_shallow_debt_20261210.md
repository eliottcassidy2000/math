# Erdős #7: an absent pure prime is not a single pure label

Keep the [joint smooth/late screen](https://github.com/eliottcassidy2000/math/commit/4c1f6453654784ee557348285720ef941baf891d) for live ternary leaves of a hypothetical distinct odd covering system of depth at most two. The two states “no projected rule of pure cofactor \(p\)” and “exactly one such rule” both contribute **zero extras**, but are not equivalent. Measuring them separately proves:

* A seven-extra leaf must double at 5 **and have an active pure-7 label**. If the double-at-5 leaf has no pure-7 label, it needs at least eight extras.
* If neither pure cofactor 5 nor 7 is represented on a live leaf, it needs at least **18** extras.
* Omitting bare modulus 5 or 7 gives larger global activation debts. For live-leaf shapes with 5, 6, 8, 9 leaves, the debts with no bare 5 are **69, 85, 119, 136**; with no bare 7, **58, 73, 103, 118**; with neither, **74, 92, 128, 146**. These are necessary activation counts, not counts of distinct original moduli.

## Preserve the full missing-prime coordinate

Let \(k_p\in\{0,1,2,3\}\) count distinct active residues at the pure cofactor \(p=5,7\), and put \(a=(k_5-1)_+\), \(b=(k_7-1)_+\). The prior joint screen removed one artificial first-digit class when \(k_p=0\); retain the entire coordinate instead. Hence the early reference has fractions \(X=(5-k_5)/5\), \(Y=(7-k_7)/7\). Its law remains product Haar across the two retained coordinate sets, and the deeper primary and extra bounds from the previous joint screen are unchanged as formulas, with these new denominators. For \(k\) further extras after the first-power groups, run the same three-bank test \(\min_{s+n+t=k}(S(s)P(n)-C(t))>U\).

Here \(U\) is a strict upper bound on late-primary loss and \(L\) a strict lower bound on the left-hand side, both in thousandths:

| \(k_5,k_7\) | Further extras excluded \(k\) | \(U\) | \(L\) | Total extras necessary |
|---|---:|---:|---:|---:|
| 3,0 | 5 | 322 | 345 | 8 |
| 2,0 | 10 | 230 | 236 | 12 |
| 0,0 | 17 | 157 | 166 | 18 |
| 1,0 | 14 | 185 | 188 | 15 |
| 0,1 | 16 | 172 | 173 | 17 |
| 0,2 | 14 | 193 | 203 | 16 |
| 0,3 | 11 | 224 | 249 | 14 |

All smaller \(k\) are also excluded by monotonicity in the relaxed budget. In the three-bank replay, the late pure list now extends to 41; the smallest needed cap there still dominates the cap at 43 and after each distortion jump, and the mixed exponent and \(q>4000\) tail tests check the first 18 bank slots. The moment replay is identical to the previous joint screen except for its seven initial marginal pairs.

For the placement replay enumerate all equality patterns among the three depth labels for each early prime, separately from their ternary supports. A label counts as present even when no extra is incurred. Enumerating support allows inactive blocks and leaves and all cofactor-label coincidences, so any actual covering chart occurs among the enumerated possibilities. Keeping the bare-representative flag gives the three conditional global columns above. No unrestricted covering conjecture, or even the whole shallow branch, is settled.

## Exact replay: bank thresholds and placement

```js

const f=(n,d=1)=>[BigInt(n),BigInt(d)], one=f(1), zero=f(0);
const add=([a,b],[c,d])=>[a*d+c*b,b*d], sub=([a,b],[c,d])=>[a*d-c*b,b*d];
const mul=([a,b],[c,d])=>[a*c,b*d], div=([a,b],[c,d])=>[a*d,b*c];
const cmp=([a,b],[c,d])=>a*d-c*b, pos=x=>cmp(x,zero)<0n?zero:x;
const lt=(a,b)=>cmp(a,b)<0n, min=(a,b)=>lt(a,b)?a:b;
const fold=A=>A.reduce(add,zero), prefix=(A,k)=>fold(A.slice(0,k));
const dup=A=>A.sort((a,b)=>lt(a,b)?1:lt(b,a)?-1:0).flatMap(x=>[x,x]);
const primes=[11,13,17,19,23,29,31,37,41];
const W=p=>f(1000,p*(p<25?700:p<100?670:600));
const P=(k)=>primes.reduce((z,p,j)=>mul(z,sub(one,mul(f(Math.max(0,Math.min(2,k-2*j))),W(p)))),one);
const N=4000;
const factors=q=>{
 let x=q,F=[];
 for(let p=5;p*p<=x;p+=2)if(!(x%p)){F.push(p);while(!(x%p))x/=p;}
 if(x>1)F.push(x);return F;
};
const mixed=[];
for(let i=1;i<=8;i++)for(let j=1;j<=8;j++)mixed.push(f(1n,5n**BigInt(i)*7n**BigInt(j)));
const M=dup(mixed);
if(!lt(f(1n,5n**9n*7n),M[17]))throw Error("mixed tail");
function screen(a,b,k,g5=4-a,g7=6-b){
 const X=f(g5,5),Y=f(g7,7),R=mul(X,Y);
 const later=[];
 for(let q=11;q<=N;q+=2)if(q%3){
  const F=factors(q);
  if(F.at(-1)<11||F[0]===q)continue;
  let v=f(1,q);
  for(const p of F)v=mul(v,p===5?div(one,X):p===7?div(one,Y):f(1000,p<25?700:p<100?670:600));
  later.push(v);
 }
 const C=dup(later);
 const [g,h]=mul(R,C[17]);
 if(g**4n*BigInt(N)**3n<=h**4n)throw Error("composite tail");
 const axis=(p,s)=>fold(Array.from({length:s},(_,j)=>f(1n,BigInt(p)**BigInt(2+(j>>1)))));
 const A=Array.from({length:k+1},(_,s)=>pos(sub(sub(X,f(1,20)),axis(5,s))));
 const B=Array.from({length:k+1},(_,s)=>pos(sub(sub(Y,f(1,42)),axis(7,s))));
 const S=Array.from({length:k+1},(_,s)=>{
  let r=one;
  for(let i=0;i<=s;i++)for(let j=0;j<=s-i;j++){
   const l=div(pos(sub(sub(mul(A[i],B[j]),f(1,24)),prefix(M,s-i-j))),R);
   r=min(r,l);
  }
  return r;
 });
 let r=one;
 for(let n=0;n<=k;n++)for(let s=0;s<=k-n;s++)r=min(r,sub(mul(S[s],P(n)),prefix(C,k-n-s)));
 return r;
}
const grid=[[2,0,2,7,5,322,345],[1,0,3,7,10,230,236],
 [0,0,5,7,17,157,166],[0,0,4,7,14,185,188],
 [0,0,5,6,16,172,173],[0,1,5,5,14,193,203],[0,2,5,4,11,224,249]];
for(const [a,b,x,y,k,U,L] of grid){
 if(L<=U||!lt(f(L,1000),screen(a,b,k,x,y)))throw Error([a,b,k]);
}
const base=[[14,13,12],[11,11,10],[7,7,7]];
const debt=(ka,kb)=>{
 const a=ka?ka-1:0,b=kb?kb-1:0;
 if(!ka&&!kb)return 18;
 if(!ka)return [17,16,14][b];
 if(!kb)return [15,12,8][a];
 return base[a][b];
};
function census(shape){
 const B=shape.flatMap((n,j)=>Array(n).fill(j)), I=B.map((_,i)=>i), D=new Map;
 for(let k=-1;k<shape.length;k++)for(let l=-1;l<B.length;l++)
 for(let a=-1;a<=2;a++)for(let b=-1;b<=2;b++)for(let c=-1;c<=2;c++){
   const row=I.map(i=>new Set([a,...(B[i]===k?[b]:[]),...(i===l?[c]:[])].filter(z=>z>=0)).size);
   D.set(+ (a>=0)+":"+row.join(""),[a>=0,row]);
 }
 const V=[...D.values()], out=[];
 for(const [a0,b0] of [[null,null],[false,null],[null,false],[false,false]]){
   let best=Infinity;
   for(const [ap,a] of V)if(a0===null||ap===a0)
   for(const [bp,b] of V)if(b0===null||bp===b0)
   best=Math.min(best,I.reduce((s,i)=>s+debt(a[i],b[i]),0));
   out.push(best);
 }return out;
}
const shapes=[[3,2],[3,3],[3,3,2],[3,3,3]];
const out=shapes.map(census);
if(JSON.stringify(out)!=="[[54,69,58,74],[67,85,73,92],[95,119,103,128],[109,136,118,146]]")throw Error(JSON.stringify(out));
```

## Exact replay: primary moments

```js
undefined
```
