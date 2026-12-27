# Four reversed arcs: exact nested threshold and finite exceptions

For a transitive base order 0,...,n-1 reverse exactly four distinct arcs.
For EVERY n>=10, the unique maximum directed Hamilton-path count in
this named base is attained at the four nested extremes

    (0,n-1),(1,n-2),(2,n-3),(3,n-4),

with

    H=24*5^(n-8)+180*4^(n-8)+254*3^(n-8)-43*2^(n-8)-37.

Unlike the three-reversal case, the nested order is NOT optimal at n=8
or n=9. At n=9 the unique maximum is 1497, versus 1479 for nested,
using (0,8),(1,6),(1,7),(2,7). This is a genuine finite exception,
with a shared endpoint, before the nested family wins from n=10 onward.

The exact all-order proof is the same positive-assignment concentration
and signed-target suffix certificate as [three reversals](https://github.com/eliottcassidy2000/math/commit/677f59e51d4427fb316bae1b8b47c237051176c6).
It is NOT a finite-order extrapolation.

## Relative endpoint shape bank

There are 900 ordered endpoint shapes with every marked vertex touched:
u=4,5,6,7,8 give 15,135,330,315,105 shapes respectively.
For an ordered subset of reversed arcs, split the Hamilton path into
ascending runs, force their endpoint contacts, and allocate other
marked vertices to runs allowed by their start/end bounds. Ordinary
vertices in each relative gap have identical allowed-run count.
Ignoring unused flipped forward contacts gives a positive sum
U(g)=sum c product r_j^g_j; inclusion-exclusion for those forward
contacts gives exact H(g), as in the three-reversal proof. All bases
r_j are in {0,1,2,3,4,5}.

Weighted AM-GM bounds U(g) by the largest value obtained by
concentrating all ordinary gap sites in a single gap. The only
separate cases are the 24 perfect matchings whose four lower labels
precede all four higher labels. For them distinguish the central gap.
If any ordinary site lies outside it, retain one such site and
concentrate all other ordinary sites by the same AM-GM argument.
If all ordinary sites are central, evaluate exact signed polynomial.

The nested signed polynomial with k=n-8 has coefficient vector
(11,-37,-43,254,180,24) on bases 0,1,...,5 (the 0 term does not
contribute for k>=1). Direct integer comparison of the 24 central
matching polynomials after shifting the exponent from k to k-1
gives nonnegative suffix coefficient sums against increasing powers,
with strict total for each other matching. The componentwise minima
over those 23 comparisons, starting at bases 1..5, are
(30,40,54,24,0). Thus nested strictly wins among central matchings
at every k>=1.

## Uniform certificate beyond n=10

The remaining positive upper bounds number 8,172. They are either
single-gap concentrations with exponent k+8-u or one-outside-site
concentrations with exponent k-1. Compare each to the nested exact
signed polynomial, shifting all exponent powers to t=k-3>=0.
The minimum suffix coefficient sums over this complete finite bank,
starting from bases 1,2,3,4,5, are

    (184,222,1242,1944,600).

All strictly positive. Summation by parts against increasing j^t
proves strict domination for every k>=3, equivalently n>=11.
The n=10 census below closes the theorem.

## Exact finite exceptions

| n | reversal triples | maximum H | # maximizers |
|---:|---:|---:|---:|
|4|15|5|6|
|5|210|15|15|
|6|1365|45|3|
|7|5985|145|1|
|8|20475|457|1|
|9|58905|1497|1|
|10|148995|5557|1|

At n=7 maximum reversals are (0,4),(0,5),(1,6),(2,6);
at n=8 they are (0,7),(1,5),(1,6),(2,6);
at n=9 they are (0,8),(1,6),(1,7),(2,7).
At n=10 the unique maximum is nested as claimed. The finite census
uses the exact signed polynomial for each relative shape and every
composition of the gap lengths.

## Executable integer certificate

```js
function comb3(E){let out=[];for(let a=0;a<E.length;a++)for(let b=a+1;b<E.length;b++)for(let c=b+1;c<E.length;c++)for(let d=c+1;d<E.length;d++)out.push([E[a],E[b],E[c],E[d]]);return out}
function orders(n){let out=[];function rec(a){out.push(a);for(let i=0;i<n;i++)if(!a.includes(i))rec(a.concat(i))}rec([]);return out}
function pol(u,E,exact){const G=new Map;function add(v,c){let k=v.join(",");G.set(k,(G.get(k)||0)+c)}
for(const O of orders(E.length)){let s=O.length,lo=Array(s+1).fill(-1),hi=Array(s+1).fill(u),a=Array(u).fill(-1),bad=false;for(let r=0;r<s;r++){const [x,y]=E[O[r]];hi[r]=y;lo[r+1]=x;for(const [v,i] of [[y,r],[x,r+1]])if(a[v]>=0&&a[v]!==i)bad=true;else a[v]=i}if(bad||lo.some((x,r)=>x>hi[r]))continue;for(let v=0;v<u;v++)if(a[v]>=0&&(v<lo[a[v]]||v>hi[a[v]]))bad=true;if(bad)continue;
const base=Array.from({length:u+1},(_,g)=>Array.from({length:s+1},(_,r)=>+(lo[r]<g&&hi[r]>=g)));
function rec(v){if(v===u){let forb=[];if(exact)for(let i=0;i<E.length;i++)if(!O.includes(i)){let [x,y]=E[i];if(a[x]===a[y]&&!a.slice(x+1,y).includes(a[x]))forb.push([x,y,a[x]])}
for(let mask=0;mask<(1<<forb.length);mask++){const B=base.map(x=>x.slice());let sign=1;for(let j=0;j<forb.length;j++)if(mask>>j&1){sign=-sign;let [x,y,r]=forb[j];for(let g=x+1;g<=y;g++)B[g][r]=0}add(B.map(x=>x.reduce((a,b)=>a+b,0)),sign)}return}
if(a[v]>=0){rec(v+1);return}for(let r=0;r<=s;r++)if(v>=lo[r]&&v<=hi[r]){a[v]=r;rec(v+1);a[v]=-1}}
rec(0)}
return [...G].filter(([k,c])=>c).map(([k,c])=>[k.split(",").map(Number),c])}
function core(){let all=[];for(let u=3;u<=8;u++){let E=[];for(let a=0;a<u;a++)for(let b=a+1;b<u;b++)E.push([a,b]);for(let arcs of comb3(E))if(new Set(arcs.flat()).size===u){let ex=pol(u,arcs,true),upper=pol(u,arcs,false);all.push({u,arcs,ex,upper})}}return all}
function evalp(p,gaps){let tot=0;for(let [v,c] of p){let w=c;for(let i=0;i<v.length;i++)w*=v[i]**gaps[i];tot+=w}return tot}
function concentrate(p,g){let C=Array(6).fill(0);for(let [v,c] of p)C[v[g]]+=c;return C}
function fixedone(p,g,h){let C=Array(6).fill(0);for(let [v,c] of p)C[v[h]]+=c*v[g];return C}
const C=core(),target=[11,-37,-43,254,180,24],Min=Array(6).fill(Infinity),M2=Array(6).fill(Infinity);let tests=0,cent=0;
function certify(p,shift){let D=target.map((v,i)=>v*i**3-p[i]*i**(3+shift)),sum=0;for(let j=5;j>=1;j--){sum+=D[j];Min[j]=Math.min(Min[j],sum);if(sum<=0)throw Error("suffix")}tests++}
for(const g of C){const central=g.u===8&&g.arcs.every(([a,b])=>a<4&&b>=4);
 if(central){let p=concentrate(g.ex,4);const nested=JSON.stringify(g.arcs)===JSON.stringify([[0,7],[1,6],[2,5],[3,4]]);
   if(nested){if(p.join(",")!==target.join(","))throw Error("nested")}
   else{let sum=0;for(let i=5;i>=1;i--){sum+=(target[i]-p[i])*i;M2[i]=Math.min(M2[i],sum);if(sum<0)throw Error("central")}if(sum<=0)throw Error("tie");cent++}
   for(let a=0;a<=8;a++)if(a!==4)for(let b=0;b<=8;b++)certify(fixedone(g.upper,a,b),-1);
 }else for(let h=0;h<=g.u;h++)certify(concentrate(g.upper,h),8-g.u);
}
if(tests!==8172||cent!==23||Min.slice(1).join(",")!=="184,222,1242,1944,600"||M2.slice(1).join(",")!=="30,40,54,24,0")throw Error("certificate");
function visit(n,u,f){let a=[];function rec(rem,g){if(g===u){a.push(rem);f(a);a.pop();return}for(let i=0;i<=rem;i++){a.push(i);rec(rem-i,g+1);a.pop()}}rec(n-u,0)}
for(let n=4;n<=10;n++){let best=0,when=[],count=0;for(const g of C){if(g.u>n)continue;visit(n,g.u,arr=>{count++;let v=evalp(g.ex,arr);if(v>best){best=v;when=[]}if(v===best){let labels=[],x=-1;for(let i=0;i<g.u;i++){x+=arr[i]+1;labels.push(x)}when.push(g.arcs.map(([a,b])=>[labels[a],labels[b]]))}})}console.log({n,count,best,ach:when.length,when})}
```

The proof highlights a finite-to-infinite phenomenon: interleaved/shared
contacts can win in a small board, but the main bases of the positive
assignment polynomial select nested separated extremes at larger orders.
This does not say any optimal unrestricted tournament lies near a
transitive base, nor imply Chan--Pak.
