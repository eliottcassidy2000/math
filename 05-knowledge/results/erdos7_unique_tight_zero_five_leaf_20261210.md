# Erdős #7: every tight zero-five leaf doubles both 11 and 13

2026-12-10. Extend [Gauss's conditional seven cap](erdos7_conditional_seven_cap_kills_143_20261210.md). In the same ternary-depth-two chart, a live leaf with no extra at cofactor 5 that attains the current minimum for its \((a,b)\) row must have **two extras at each of cofactors 11 and 13**. Consequently at most one such zero-five leaf can be tight anywhere in the cover. With 5, 6, 8, 9 live leaves the unconditional activation minima strengthen from \(47,58,84,97\) to **\(48,60,87,101\)**. These are necessary counts, not a cover exclusion.

## Take the secant from the pure-seven baseline

In the primary-only distortion at 7, write the Haar fiber fraction as \(\alpha(x)\). Its pure-\(7^j\) contribution is at most \(1/6\); let \(u(x)\) be the sum of the mixed \(5^i7^j\) contributions, before union. For a surviving 5-region \(A\) of Haar mass under the distorted marginal \(\nu(A)\), the inherited cap gives
\[
 \int_A u\,d\nu\le\sum_{i,j\ge1}(4/3)5^{-i}7^{-j}=1/18 .
\]
The exact maximum fiber multiplier from [Dai–Li–Li–Yi's distortion formula](https://arxiv.org/html/2611.15110v1#S2) is bounded by \(g(\alpha)=\min((1-\alpha)^{-1},10/7)\), continued by the constant at \(\alpha=1\). Up to the clipping point \(\alpha=3/10\) the curve is convex. Since \(\alpha\le1/6+u\), its secant from \(1/6\) to the clip, continued as a line, gives the pointwise bound
\[
      g(\alpha)\le 6/5+(12/7)u .
\]
Beyond the clipping point that line is at least the constant cap. Hence the integrated multiplier on \(A\) is at most \((6/5)\nu(A)+2/21\), and the early survivor satisfies
\[
 r''\ \ge\ (1-4a/15)(1-6b/35)-2b/147 .
\]
The old four-bank product applies with this \(r''\): we have changed only the early conditional union bound.

## Keep one marked prime out of the optimal product

On a tight zero-five leaf the \(b=0,1,2\) totals are \(13,11,9\). For each, separately cap the prime slab's multiplicity at 11 and at 13 to one. Optimize the rest of the slab by dynamic programming on the number of labels placed, allowing zero, one, or two per prime. To optimize a prescribed \(p\)-label slab with a single restricted prime, the first \(p+2\) primes suffice: a later occupied position can otherwise move to an earlier unoccupied unrestricted prime of at least its weight. The other banks remain exactly those of the parent calculation, with the same rational tail check.

Every allocation with either cap fails \(1463/2000\). For orientation, the outward ceilings on the six maximal coverage bounds (row \(b\), columns cap at 11 / cap at 13) are
\[
 \begin{pmatrix}
 .707621&.719989\\
 .707498&.719007\\
 .718653&.727853
 \end{pmatrix}.
\]
The comparisons in the replay are exact, not decimal. Thus both doubles are forced. A double at 11 on one leaf needs all three original rules with moduli \(11,3\cdot11,9\cdot11\) to be active on that same leaf, with distinct projected labels. The last rule can lay claim to only one residue mod 9. Two different zero-five leaves therefore cannot both attain their local minima.

## The global correction

In the four live-leaf shapes from the parent note, enumerate the distinct activation patterns from three depth labels for each of the two early primes (three arbitrary symbols, with an absent option, cover every equality pattern). Charge the parent local matrix and add \((\#\{a=0\}-1)_+\). The minima are \(48,60,87,101\). They are unconditional within the depth-two branch and apply without assuming that either early prime has a bare modulus. They do not exclude all shallow covers.

### Exact replay

```js
const f=(a,b=1)=>[BigInt(a),BigInt(b)], Z=f(0), O=f(1);
const add=([a,b],[c,d])=>[a*d+b*c,b*d], sub=([a,b],[c,d])=>[a*d-b*c,b*d];
const mul=([a,b],[c,d])=>[a*c,b*d], div=([a,b],[c,d])=>[a*d,b*c];
const cmp=([a,b],[c,d])=>a*d-b*c, sc=(k,x)=>mul(f(k),x), comp=x=>sub(O,x);
const positive=x=>cmp(x,Z)>0n?x:Z;
const tau=f(1463,2000), w5=f(4,15), w7=f(10,49);
const N=4000, banks=Array.from({length:4},()=>[]);
for(let q=11;q<=N;q+=2)if(q%3){
 let n=q, F=[];
 for(let p=5;p*p<=n;p+=2)if(n%p===0){F.push(p);while(n%p===0)n/=p;}
 if(n>1)F.push(n);
 let w=f(1,q);
 for(const p of F)w=mul(w,f(1000,p===5?750:p<25?700:p<100?670:600));
 const early=q%5===0||q%7===0;
 banks[early?(F.at(-1)<11?2:3):(F[0]===q?0:1)].push({q,w});
}
for(const bank of banks){
 bank.sort((a,b)=>cmp(b.w,a.w)>0n?1:cmp(b.w,a.w)<0n?-1:0);
 const [a,b]=bank[5].w;
 if(a**4n*BigInt(N)**3n<=b**4n)throw Error("bank tail");
}
const sums=banks.map(B=>{
 const A=[Z];for(let i=0;i<16;i++)A.push(add(A[i],B[i>>1].w));return A;
});
const P=[O];
for(let i=1;i<=16;i++){
 const j=(i-1)>>1, m=1+(i%2===0);
 P.push(mul(P[i-m],comp(sc(m,banks[0][j].w))));
}
const H=(a,b,s,c,t,p,surv=P[p])=>{
 const early=sub(mul(comp(sc(a,w5)),comp(f(6*b,35))),f(2*b,147));
 return add(comp(mul(positive(sub(early,sums[2][s])),
                     positive(sub(surv,sums[1][c])))),sums[3][t]);
};
function* allocations(L){
 for(let s=0;s<=L;s++)for(let c=0;c<=L-s;c++)for(let t=0;t<=L-s-c;t++)
  yield [s,c,t,L-s-c-t];
}


function bestPrime(p,capAt){
 let z=Array(p+1).fill(null);z[0]=O;
 for(let j=0;j<=p+1;j++){
  let nx=z.slice();
  for(let k=0;k<=p;k++)if(z[k])for(let t=1;t<=Math.min(j===capAt?1:2,p-k);t++){
   let y=mul(z[k],comp(sc(t,banks[0][j].w)));
   if(!nx[k+t]||cmp(nx[k+t],y)>0n)nx[k+t]=y;
  }
  z=nx;
 }
 return z[p];
}
const d=[[13,11,9],[10,9,7],[7,7,7]];
if(banks[0][0].q!==11||banks[0][1].q!==13)throw Error('bank order');
for(let b=0;b<=2;b++)for(let which=0;which<=1;which++)
 for(const x of allocations(d[0][b]-b))
  if(cmp(H(0,b,...x,bestPrime(x[3],which)),tau)>=0n)throw Error('forced double');
const result=[];
for(const blocks of [[3,2],[3,3],[3,3,2],[3,3,3]]){
 const B=blocks.flatMap((n,j)=>Array(n).fill(j)), U=B.map((_,i)=>i), P=new Map;
 for(let k=-1;k<3;k++)for(let l=-1;l<9;l++)for(let a=-1;a<=2;a++)for(let b=-1;b<=2;b++)for(let c=-1;c<=2;c++){
  const row=U.map(i=>Math.max(0,new Set([a,...(B[i]===k?[b]:[]),...(i===l?[c]:[])].filter(z=>z>=0)).size-1));
  P.set(row.join(""),row);
 }
 const V=[...P.values()];let best=Infinity;
 for(const a of V)for(const b of V){
  const s=U.reduce((n,i)=>n+d[a[i]][b[i]],0)+Math.max(0,a.filter(x=>x===0).length-1);
  if(s<best)best=s;
 }
 result.push(best);
}
if(JSON.stringify(result)!=="[48,60,87,101]")throw Error('global');
console.log(result);
```
