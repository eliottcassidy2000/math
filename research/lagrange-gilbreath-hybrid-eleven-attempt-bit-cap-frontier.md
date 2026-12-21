# Eleven hybrid Gilbreath attempts: a 47-to-73 precision step

Use the hundred-panel actual-transcript fixture and [the hybrid prime/interior observer](https://github.com/eliottcassidy2000/math/blob/0c3eb8564d756ffb3fe075b39a4b4dfa34f5b7d3/research/erdos-gilbreath-hybrid-interior-prime-erasure-minimum.md), with at most one flagged whole-site erasure and no rereads. Here charge a prime residue modulo m its full width ceil(log₂ m), and each positive named divisor check one bit. Do not charge for the named strict gap-position fact or for addresses. A common cap K limits each prime-site modulus and each individual interior divisor (not their product). This compares bit costs under an explicitly richer observer, not the cost of obtaining the strict gap positions.

With 11 adaptive site attempts and K≤73, the exact frontier is:

| Ceiling K | Minimum charged bits, worst case |
|---:|---:|
| ≤46 | impossible |
| 47–72 | 11 |
| 73 | 9 |

The two mandatory small arithmetic reports on the eight isolated panels cost one bit each; six panels need only gap-position certificates. Take their spare sites from [Hardy's replay](https://github.com/eliottcassidy2000/math/blob/a280a4063f9d06ec98b4745fbea7f3da12324ba5/research/hardy-gilbreath-interior-gap-marks-one-erasure.md). At these caps no overlap site works alone, and the overlap therefore has the same three-attempt graph condition as the [prime-only middle frontier](https://github.com/eliottcassidy2000/math/blob/14c2f632f766a0cd3105661358e48075d6fa9f2e/research/lagrange-gilbreath-bit-cost-at-middle-modulus-frontiers.md).

## Policies

At cap 47, first try strict interior 435643 with divisors {13,31,47}. If successful, try interior 435689 with {19}, reserving interior 435693 with {3,17} as replacement. If the first report is erased, use prime anchor 435733 mod 31 and interior 435689 with {19}. These give overlap branch costs at most max(3+1+2,3+5+1)=9. This is the branch where mixing helps: the erased first mark is replaced by a clean pair with one report on each carrier.

At cap 73 keep the first choice and its two neighbours, but after loss of the first report use interior 435705 with {31} and interior 435591 with {13,17,73}. The overlap then costs max(3+1+2,3+1+3)=7. On either policy the clean path costs only four bits in the overlap, so erasure in a paid isolated panel does not increase the stated worst case.

## Exact lower bound and replay

The graph uses actual prime sites and all odd interior locations. A prime-site report at the i-th prime constrains phase x−z_i modulo its full modulus; an interior site x in the i-th actual gap constrains phase S_i−z_i for each promised divisor, and rejects any tape with gap length at most x−S_i. Modulus two cannot individually veto any candidate. Joint phases clash exactly at the gcd when both sites constrain the same tape. Thus OR of single veto masks and the pair clash mask is exact, including mixed pairs.

The root must have two clean-pair neighbours on distinct physical sites, and a clean pair avoiding the root site. At each cap, compute the width of the root plus the maximum of the sum of its two cheapest distinct-site neighbour widths and the cheapest disjoint clean-pair width. No good root exists below 47. The minima for the overlap are 9 at every cap from 47 through 72 and 7 at cap 73. Worst-case overlap loss consumes the only erasure, so the two paid isolated certificates add two bits to those lower bounds.

Take `unresolved` from the [indexed-panel replay](https://github.com/eliottcassidy2000/math/blob/main/research/hardy-gilbreath-hundred-panels-anchor-prime-ceiling-frontier.md), stopping before `const split`.
```js
const H=unresolved.filter(g=>g.p===435817||g.p===435859),
 T=H.flatMap((g,j)=>g.bad.map(c=>({s:g.C,c,j}))),M=73,U=(1n<<146n)-1n;
const C=new Map([...new Set(H.flatMap(g=>g.C))].map(x=>
 [x,{p:true,I:H.map(g=>g.C.indexOf(x))}]));
for(let j=0;j<2;j++)for(let i=0;i<H[j].C.length-1;i++)
 for(let x=H[j].C[i]+2;x<H[j].C[i+1];x+=2){
   const z=C.get(x)??{p:false,I:[-1,-1]};
   if(z.p)throw Error('carriers overlap');z.I[j]=i;C.set(x,z);
 }
const X=[...C.keys()].sort((a,b)=>a-b),pow=T.map((_,i)=>1n<<BigInt(i));
const gcd=(a,b)=>{while(b)[a,b]=[b,a%b];return a;};
const sp=new Uint16Array(M+1);
for(let p=2;p<=M;p++)if(!sp[p])for(let j=p;j<=M;j+=p)if(!sp[j])sp[j]=p;
const V=X.map(x=>{
 const {p,I}=C.get(x),al=T.map(({s,c,j})=>I[j]<0?null:s[I[j]]-c[I[j]]);
 const masks=Array(M+1).fill(0n);let base=0n;
 for(let k=0;k<T.length;k++)if(al[k]!==null){
   const {s,c,j}=T[k],i=I[j];
   if(!p&&c[i+1]-c[i]<=x-s[i])base|=pow[k];
   for(let q=3;q<=M;q++)if(sp[q]===q&&(p||x%q===0)&&c.some(v=>(al[k]+v)%q===0))
     masks[q]|=pow[k];
 }
 const vs=[];
 if(p){const a=masks.map(()=>0n);for(let m=2;m<=M;m++){
   a[m]=a[m/sp[m]]|masks[sp[m]];
   vs.push({m,K:m,b:Math.ceil(Math.log2(m)),v:a[m]});
 }}else{
   const f=masks.map((_,q)=>q).filter(q=>q>=3&&sp[q]===q&&x%q===0);
   for(let n=0;n<1<<f.length;n++){
     const q=f.filter((_,j)=>n>>j&1);
     vs.push({m:q.reduce((a,b)=>a*b,1),K:Math.max(1,...q),b:q.length,
              v:q.reduce((a,b)=>a|masks[b],base)});
   }
 }
 if(vs.some(z=>z.v===U))throw Error('singleton');
 return {al,vs};
});
const A=V.map(z=>z.vs.map(()=>[])),E=[];
for(let i=0;i<X.length;i++)for(let j=0;j<i;j++){
 const a=V[i],b=V[j],D=T.map((_,k)=>a.al[k]===null||b.al[k]===null
   ?0:a.al[k]-b.al[k]),memo=new Map([[1,0n]]);
 function clash(g){
  if(!memo.has(g))memo.set(g,D.reduce((m,d,k)=>d%g?m|pow[k]:m,0n));
  return memo.get(g);
 }
 for(let u=0;u<a.vs.length;u++)for(let v=0;v<b.vs.length;v++){
   const p=a.vs[u],q=b.vs[v];
   if((p.v|q.v|clash(gcd(p.m,q.m)))!==U)continue;
   A[i][u].push([q.K,q.b,j]);A[j][v].push([p.K,p.b,i]);
   E.push([Math.max(p.K,q.K),p.b+q.b,i,j]);
 }
}
function best(K){
 let r=Infinity;
 for(let i=0;i<X.length;i++)for(let u=0;u<A[i].length;u++){
   const x=V[i].vs[u];if(x.K>K)continue;
   const N=A[i][u].filter(a=>a[0]<=K).sort((a,b)=>a[1]-b[1]);
   if(!N.length)continue;
   const y=N.find(z=>z[2]!==N[0][2]);if(!y)continue;
   const p=E.filter(e=>e[0]<=K&&e[2]!==i&&e[3]!==i).sort((a,b)=>a[1]-b[1])[0];
   if(p)r=Math.min(r,x.b+Math.max(N[0][1]+y[1],p[1]));
 }return r;
}
if(E.length!==88||best(46)!==Infinity||best(47)!==9||best(72)!==9||best(73)!==7)
 throw Error('hybrid frontier');
```

No new arithmetic bound on arbitrary consecutive primes follows. The [frieze gluing card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/precision-simplex-cycle-frieze-gluing.md) supplies the useful analogue: charge the two kinds of local marks differently, but enforce exactly the same compatibility test on their common phase.
