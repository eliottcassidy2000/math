# The Eisenstein norm-three bit has sparse words and exact return gaps

The [marked 7/349 rational-height shell test](https://github.com/eliottcassidy2000/absolute-shtuka/blob/4aa9e28428345b0f33bf736247b19905d629fe25/sources/bombieri-lang-eisenstein-marked-rational-height-exact-two-shells.md) chooses the norm-three candidate exactly when the generator phase modulo T=π/3 lies in I=(0,L), with L=arg(4+ω)=atan(√3/7). This note resolves the entire return-gap distribution on four precision directions and the finite-word complexity, beyond the [one-point frequency](https://github.com/eliottcassidy2000/absolute-shtuka/blob/3d027fcd137bc2f1e6a64dcc43cb3dfb8d9a62b4/sources/bombieri-lang-eisenstein-marked-height-angle-frequency.md) and [two-point lag correlation](https://github.com/eliottcassidy2000/absolute-shtuka/blob/04f6662e0051d89630f0b9b7c58ab2577fb15d0c/sources/bombieri-lang-eisenstein-winning-shell-lag-correlations.md).

## Exact first-return law

Write a=arg(3+ω), b=−arg(17−3ω), both positive. For step u, start at a winning phase x∈I. The table gives the first return times on the three increasing x intervals split by c₁,c₂. Each time has limiting fraction its interval length divided by L among wins. Reversing a step reflects x↦L−x and preserves the probabilities.

| Direction u | c₁ | c₂ | Return times in order |
|---|---|---|---|
| a (7 rail) | L+2T−7a | T−3a | 7,10,3 |
| b (reversed 349 rail) | L−b | T−6b | 1,7,6 |
| a−b (raise both depths) | L−(a−b) | T−5(a−b) | 1,6,5 |
| a+b (opposed depths) | L+3T−7(a+b) | T−2(a+b) | 7,9,2 |

Both sides of each internal cut are tested in the replay. The table asserts the open chambers; boundary phases have zero frequency. On the marked forward rays from the depth origin, noninitial phases are not on the chamber endpoints: reaching the upper edge would introduce a norm-13 prime, and reaching the lower edge at positive depth would contradict distinct marked primes. For the opposed-depth step only finite portions lie in a fixed nonnegative-depth box, but the law applies to its angular rotation and growing such segments with uniform starting phase.

For a given u, cut I by the shifted endpoints −nu and L−nu modulo T through the last return time. The first return is constant on each resulting piece. The code compares angles exactly: rotate Eisenstein x+yω by a unit into 0≤y<x, then order by y/x. Checking a positive sum of the endpoint vectors tests the interior without floating point. Both roots are nonreal and supported on distinct split primes; the pair a,b is rationally independent modulo T by taking the valuation of z/conj(z) at marked primes 7 and 349. Thus each listed step is irrational and the interval probabilities follow by equidistribution.

## Exactly two words per marked depth once the window covers

For any finite set F of N distinct depth offsets, read the binary shell indicator over F while moving the common phase. Its 2N endpoints are pairwise different: distinct starts would contradict the 7/349 valuations, and a start coinciding with an end would also have to account for the separate norm-13 factor 4+ω. The open components of the complement of those endpoints give 2N cells. Any nonzero word occurs on exactly one cell: fix one of its positive arcs, which has width L<T/2. Inside it, any other positive or negative bit only trims from its ends, because every tested arc has the same width. Intersections stay intervals. The all-zero word is the only possible duplicate: if the uncovered set has g>0 components, the number of words is exactly 2N−g+1, and if there is no uncovered phase it is 2N. Boundary phases add no words, since just one bit can change at an endpoint and its boundary value matches the zero side. All open cells are witnessed along any sufficiently long irrational depth rail.

For the four directions in the table the exact first 1-cover widths are respectively **10,7,6,9**. The replay verifies cover by checking the largest circular gap among the starting angles of the translated arcs (for a singleton the gap is T). Therefore above these widths the count is exactly 2N, not merely O(N), compared with 2^N in an independent bit model. And the lag correlations cannot mix: infinitely many nonzero lag angles approach 0, giving overlap approaching L; there are also infinitely many zero-overlap lags. Thus even a sharp angular frequency is not a finite-memory or independence claim.

The mechanism is a common phase with translated windows, not the four-basis envelope for *matrix* height. It does not recover the pinned affine comparison, a general mixed-characteristic datum, or absolute-shtuka descent.

```js
const mul=([a,b],[c,d])=>[a*c-b*d,a*d+b*c-b*d],inv=([a,b])=>[a-b,-b];
const turn=[1n,1n],one=[1n,0n],alpha=[3n,1n],beta=inv([17n,-3n]),ell=[4n,1n];
function reduce(z){for(let j=0;j<6;j++,z=mul(z,turn))if(z[0]>z[1]&&z[1]>=0n)return z;throw Error("zero");}
const angleCompare=(a,b)=>{let d=a[1]*b[0]-a[0]*b[1];return d<0n?-1:d>0n?1:0;};
const rs=(a,b)=>reduce(mul(a,b));
function words(z,N){
 let p=one,A=[];for(let i=0;i<N;i++,p=rs(p,z))A.push(p);return A;
}
function unique(A){return A.sort(angleCompare).filter((p,i)=>!i||angleCompare(p,A[i-1]));}
function certificate(z,K){
 const P=words(z,K+1),A=[one,ell];
 for(const p of P.slice(1))for(const q of [reduce(inv(p)),rs(ell,inv(p))])if(angleCompare(q,one)>0&&angleCompare(q,ell)<0)A.push(q);
 const U=unique(A),R=[];
 for(let i=0;i+1<U.length;i++){
   const a=U[i],b=U[i+1],x=[a[0]+b[0],a[1]+b[1]];
   const n=P.findIndex((p,n)=>n>0&&angleCompare(rs(x,p),ell)<0);
   if(n<1)throw Error("uncovered return");
   if(R.at(-1)?.n===n)R.at(-1).end=b;else R.push({n,begin:a,end:b});
 }
 for(let n=1;n<K;n++){
   const u=unique(words(z,n));
   const count=u.filter((x,i)=>angleCompare(rs(u[(i+1)%n],inv(x)),ell)>0).length;
   if(n>1&&!count)throw Error("earlier coverage");
 }
 const q=unique(words(z,K));if(q.some((x,i)=>angleCompare(rs(q[(i+1)%K],inv(x)),ell)>0))throw Error("coverage");
 return R;
}
const zz=[alpha,beta,rs(alpha,inv(beta)),rs(alpha,beta)],ks=[10,7,6,9];
const r=zz.map((z,i)=>certificate(z,ks[i]));
const expected=[[7,10,3],[1,7,6],[1,6,5],[7,9,2]];
if(r.some((x,i)=>x.map(y=>y.n).join()!==expected[i].join()))throw Error("return intervals");
const expect=[[[7,true,2],[3,false,1]],[[1,true,0],[6,false,1]],[[1,true,0],[5,false,1]],[[7,true,3],[2,false,1]]];
for(let i=0;i<4;i++)for(let j=0;j<2;j++){
 const [n,fromL]=expect[i][j];const ans=rs(fromL?ell:one,inv(words(zz[i],n+1)[n]));
 if(angleCompare(ans,r[i][j].end))throw Error("boundary");
}
return r;
```

## Mixed rectangle frontier

For adjacent depth rectangles (u 7-depths by v 349-depths), the minimal sizes that eliminate the all-loss pattern are **(1,7), (2,5), (3,2), (10,1)**. The one-dimensional covers bound the rectangle search to u≤10,v≤7. Place phases i·a−j·b on the circle, sort them, and check all consecutive gaps including wrap; the maximum must be strictly below L. All equality cases are excluded by the norm-13 endpoint test. After the declarations in the first replay and before its final return, the following gives the exact Pareto frontier:

```js
const P=[];for(let u=1;u<=10;u++)for(let v=1;v<=7;v++){const G=unique(words(alpha,u).flatMap(x=>words(inv(beta),v).map(y=>rs(x,y))));if(G.length>1&&G.every((x,i)=>angleCompare(rs(G[(i+1)%G.length],inv(x)),ell)<0))P.push([u,v]);}const frontier=P.filter(([u,v])=>!P.some(([s,t])=>s<=u&&t<=v&&(s<u||t<v)));
if(JSON.stringify(frontier)!=="[[1,7],[2,5],[3,2],[10,1]]")throw Error("rectangle frontier");
```
