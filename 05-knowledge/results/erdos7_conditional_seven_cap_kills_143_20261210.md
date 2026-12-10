# Erdős #7: conditional seven cap kills the 143 chart

In a hypothetical distinct odd cover of ternary depth at most two, use the definitions of live leaves, primary rules, extra labels and \((a,b)\) from the [early activation matrix](erdos7_six_extra_double_five_and_seven_erdos_20261210.md). Retain the [exclusion of all six-extra leaves](erdos7_six_extra_excluded_ghost_cell_erdos_20261210.md). **A seven-extra leaf of type \((1,2)\) cannot have a coprime-to-35 composite extra.** In particular the [last \(143\) chart](https://github.com/eliottcassidy2000/math/commit/58b181c7d5f2171e6b159245c778e683b7d69e82) is impossible. Also every live \((1,1)\) leaf requires at least nine extras even without an inherited smooth label.

## Average the actual fiber multiplier

Keep the same measure and the primary-union bound from [weighted collision debt](erdos7_weighted_ternary_collision_debt_erdos_20261210.md). Let \(\nu\) be the marginal at 5, \(A\) the complement of the \(a\) extra mod-5 classes, and \(\alpha(x)\) the 7-fiber Haar fraction at \(x\) occupied by primary rules with largest prime 7. With at most one primary at each \(5^i7^j\),
\[
\int_A\alpha(x)\,d\nu(x)
\le\sum_{j\ge1}7^{-j}\left(\nu(A)+\sum_{i\ge1}\frac43\,5^{-i}\right)
=\frac{\nu(A)}6+\frac1{18}.
\]
For \(i=0\) the contribution is weighted by \(\nu(A)\); for \(i>0\) use the marginal class cap at 5. No independence of residues is needed.

The 7-fiber multiplier in [Dai–Li–Li–Yi, equation (2)](https://arxiv.org/html/2611.15110v1#S2) is at most \(1+(10/7)\alpha\). On the primary-covered part it is at most one. Else it is the minimum of \(1/(1-\alpha)\) and \(10/7\): below the clipping point use \(1/(1-\alpha)=1+\alpha/(1-\alpha)\), and above it the line already dominates the constant cap. The \(b\) extra mod-7 classes therefore cover at most \(b((26/21)\nu(A)+5/63)/7\) inside \(A\). The improved lower bound for the early survivor in the old four-bank inequality is
\[
 r'=(1-4a/15)(1-26b/147)-5b/441.
\]
All later bank weights and the independent comparison for primaries remain unchanged. The old \((25,35,35,143)\) bank maximum covers less than .7151 under distortion, versus the required .7315. Exact replay also excludes every other coprime-composite bank allocation at \((1,2)\) with seven extras, and every eight-extra allocation at \((1,1)\).

## Placement consequences

The necessary matrix is now \(\bigl(\begin{smallmatrix}13&11&9\\10&9&7\\7&7&7\end{smallmatrix}\bigr)\). If two seven-extra leaves exist, the [sibling-placement argument](https://github.com/eliottcassidy2000/math/commit/58b181c7d5f2171e6b159245c778e683b7d69e82) gives a ninth extra on their third live sibling irrespective of the other labels. For 5, 6, 8 or 9 live leaves the conditional totals become **49, 62, 88, 101**, charging at least 13 per nonsibling. Unconditionally, the new matrix gives **47, 58, 84, 97**. The enumeration assigns absent or arbitrary equal/distinct labels to depth 0, 1, 2 and enumerates supports of depth-1 and depth-2 rules. Three symbols exhaust all equality patterns on the three labels. The counts are of necessary activations, not of distinct original moduli. Erdős #7 remains open.

## Exact BigInt replay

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
 const A=[Z];for(let i=0;i<12;i++)A.push(add(A[i],B[i>>1].w));return A;
});
const P=[O];
for(let i=1;i<=12;i++){
 const j=(i-1)>>1, m=1+(i%2===0);
 P.push(mul(P[i-m],comp(sc(m,banks[0][j].w))));
}
const H=(a,b,s,c,t,p,surv=P[p])=>{
 const early=sub(mul(comp(sc(a,w5)),comp(f(26*b,147))),f(5*b,441));
 return add(comp(mul(positive(sub(early,sums[2][s])),
                     positive(sub(surv,sums[1][c])))),sums[3][t]);
};
function* allocations(L){
 for(let s=0;s<=L;s++)for(let c=0;c<=L-s;c++)for(let t=0;t<=L-s-c;t++)
  yield [s,c,t,L-s-c-t];
}

const d=[[13,11,9],[10,9,7],[7,7,7]];
for(let a=0;a<3;a++)for(let b=0;b<3;b++)for(let n=7;n<d[a][b];n++)
 for(const x of allocations(n-a-b))if(cmp(H(a,b,...x),tau)>=0n)throw Error(JSON.stringify([a,b,n,x]));
const result=[];
for(const blocks of [[3,2],[3,3],[3,3,2],[3,3,3]]){
 const B=blocks.flatMap((n,j)=>Array(n).fill(j)), U=B.map((_,i)=>i), P=new Map;
 for(let k=-1;k<3;k++)for(let l=-1;l<9;l++)for(let a=-1;a<=2;a++)for(let b=-1;b<=2;b++)for(let c=-1;c<=2;c++){
  const row=U.map(i=>Math.max(0,new Set([a,...(B[i]===k?[b]:[]),...(i===l?[c]:[])].filter(z=>z>=0)).size-1));
  P.set(row.join(""),row);
 }
 const V=[...P.values()];let best=1000,wit;for(const a of V)for(const b of V){
  const s=U.reduce((n,i)=>n+d[a[i]][b[i]],0);if(s<best){best=s;wit=[a,b];}
 }
 result.push([blocks,V.length,best,wit]);
}
const special=H(1,2,3,1,0,0);
if(cmp(special,f(7151,10000))>=0n)throw Error("143 chart");
for(const x of allocations(4))if(x[1]>0&&cmp(H(1,2,...x),tau)>=0n)
 throw Error("coprime composite");
if(JSON.stringify(result.map(r=>r[2]))!=="[47,58,84,97]")throw Error("global");
```
