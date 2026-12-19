# Exact near-neutral grid repair in the order-three projective plane

This answers the [Fano follow-up](https://github.com/eliottcassidy2000/math/blob/2f74915b7088dc717f38d073fdeec6bc0d3e94aa/research/erdos935-fano-price-neutral-smith-exact-grid-premium.md) in the larger plane PG(2,3). Use the prime labels 1009, 1013, 1019, 1021, 1031, 1033, 1039, 1049, 1051, 1061, 1063, 1069, 1087 in order, threshold r=1700235868872148420204550949470955598121, demands 1/(p_i−1), and cleared grid L=278937759039648362510194800. The fractional cover on the 13 lines and its dual are both strictly positive. Retain all added remainders whose reduced cost is nonnegative, so no added remainder lowers the original fractional objective.

**Exact result.** The Smith state group has 2,916 states, (Z/3)^6 × Z/4 by the [projective-plane computation](https://github.com/eliottcassidy2000/math/blob/85767b073171e943ea7d358c953de9091bbf566d/research/littlewood-erdos935-projective-plane-smith-obstruction.md). Nine cheapest independent-threshold moves generate the whole group, with maximal twelvefold cleared reduced cost 84697235774782682. All cheaper moves generate exactly 972 states, so this maximum channel cost is sharp for generating the whole quotient. This is a cost threshold, not a claim nine is the smallest unconstrained generating set.

The exact repair of this *particular* demand uses just two seven-point supports, with multiplicities 2 and 1:
```
support (zero-based labels)       multiplier k              12 × reduced cost   copies
3,4,7,8,10,11,12                  1075138437779699038277    22527052354341194     2
0,3,6,8,9,10,12                   1034366931558406913057    84697235774782682     1
```
The actual remainder is k times the product of primes outside its support. The repaired old masses are nonnegative integers. The cover premium on the original demand scale is **129751340483465070/(12L)**. The cheapest surplus correction alone exceeds this, so allowing surplus cannot improve the result.

## Certificate method

Let M have point rows and line columns and set B(z)=4Mᵀz−(Σz)1. The integer-image condition is B(z)≡0 mod12. To encode the quotient, use any six independent rows of B mod3, plus Σz mod4: B(z) mod4 is constant, and the six selected rows span B mod3. The replay selects rows 0, 1, 2, 4, 5, 7 with zero-based plane line numbering (each line is the orthogonal locus of its nonzero projectively normalized vector). The code uses 4 times the base-3 ternary encoding plus the mod-four value.

For each support T, legal remainders are k s₀<r, where s₀=∏_(i∉T)p_i and k is coprime to ∏_(i∈T)p_i. Round k upward to the first legal value with c_T≥Σ_(i∈T)y_i; anything larger gives the same transition at greater cost. Compress to cheapest remainder for each Smith state change. Shortest paths give a lower bound on any integral exact fill; evaluating B on the displayed residual proves the shortest path lifts to nonnegative old line masses and hence gives equality. The cheapest surplus price is 12 min(y), much larger than the displayed total. All weights and all final integrality checks use exact integers.

## Replay (JavaScript; invoke the enclosed function)

```javascript
const result = (() => { 
const p=[1009n,1013n,1019n,1021n,1031n,1033n,1039n,1049n,1051n,1061n,1063n,1069n,1087n];
const sum=a=>a.reduce((s,x)=>s+x,0n),prod=a=>a.reduce((s,x)=>s*x,1n),gcd=(a,b)=>b?gcd(b,a%b):a;
const V=[];for(let a=0;a<3;a++)for(let b=0;b<3;b++)for(let c=0;c<3;c++)if([a,b,c].find(x=>x)!==undefined&&[a,b,c].find(x=>x)===1)V.push([a,b,c]);
const idx=V.map((_,i)=>i), lines=V.map(l=>idx.filter(i=>V[i].reduce((x,y,j)=>x+y*l[j],0)%3===0));
const r=prod(p), L=p.reduce((a,b)=>a*(b-1n)/gcd(a,b-1n),1n), A=p.map(b=>L/(b-1n));
const cost=T=>r+prod(p.filter((_,i)=>!T.includes(i))), C=lines.map(cost);
const Y=idx.map(i=>4n*sum(C.filter((_,j)=>lines[j].includes(i)))-sum(C));
const num=a=>lines.map(T=>4n*sum(T.map(i=>a[i]))-sum(a));
if(Y.some(v=>v<=0)||num(A).some(v=>v<=0))throw Error("nonpositive");
const encode=(a,b)=>4*a.reduceRight((s,v)=>3*s+v,0)+b;
const decode=x=>{let b=x%4;x=(x-b)/4;const a=[];for(let j=0;j<6;j++){a.push(x%3);x=Math.floor(x/3)}return [a,b];};
const mod=(a,m)=>((a%m)+m)%m, rows=lines.map(T=>idx.map(i=>T.includes(i)?0:2));const piv=[],selected=[];
for(let i=0;i<rows.length;i++){const a=rows[i].slice();for(const [k,b] of piv){const x=a[k];for(let j=k;j<13;j++)a[j]=mod(a[j]-x*b[j],3)}const k=a.findIndex(v=>v);if(k<0)continue;const x=a[k];for(let j=k;j<13;j++)a[j]=mod(a[j]*x,3);piv.push([k,a]);selected.push(i);}
if(selected.length!==6)throw Error("rank "+selected.length);
const signature=a=>encode(selected.map(i=>mod(Number(num(a)[i]%3n),3)),mod(Number(sum(a)%4n),4));
const vertices=idx.map(i=>signature(idx.map(j=>BigInt(i===j))));
const Z=Array.from({length:2916},(_,x)=>decode(x));
const add=(x,y)=>encode(Z[x][0].map((v,i)=>(v+Z[y][0][i])%3),(Z[x][1]+Z[y][1])%4);
const E=new Map;
for(let m=1;m<8192;m++){const T=idx.filter(i=>m>>i&1),s0=r/(prod(T.map(i=>p[i]))), yy=sum(T.map(i=>Y[i])); let k=(yy-12n*r+12n*s0-1n)/(12n*s0);if(k<1n)k=1n;while(T.some(i=>k%p[i]===0n))k++;if(k*s0>=r)continue;const w=12n*(r+k*s0)-yy;const d=T.reduce((a,i)=>add(a,vertices[i]),0);const e=E.get(d);if(d&&(!e||w<e.w))E.set(d,{d,w,T,k});}
const es=[...E.values()].sort((a,b)=>a.w<b.w?-1:a.w>b.w?1:0);
function span(n){const R=new Set([0]), A=[0];for(let i=0;i<A.length;i++)for(let j=0;j<n;j++){const q=add(A[i],es[j].d);if(!R.has(q)){A.push(q);R.add(q)}}return R}
let n=0, s;for(;n<=es.length;n++){s=span(n);if(s.size===2916)break;}
const target=signature(A),dist=Array(2916).fill(null),used=new Uint8Array(2916),prev=Array(2916);dist[0]=0n;
for(let z=0;z<2916;z++){let v=-1;for(let x=0;x<2916;x++)if(!used[x]&&dist[x]!==null&&(v<0||dist[x]<dist[v]))v=x;if(v===target||v<0)break;used[v]=1;for(const e of es){const u=add(v,e.d), l=dist[v]+e.w;if(!used[u]&&(dist[u]===null||l<dist[u])){dist[u]=l;prev[u]=[v,e];}}}
let path=[], at=target;while(at){const [v,e]=prev[at];path.push(e);at=v;}
const a=A.slice();for(const e of path)for(const j of e.T)a[j]--;const residue=num(a);if(residue.some(v=>v%12n||v<0n))throw Error("positive lift");
return {p,L,r,lines,selected,vertices,target,available:E.size,completeAt:n,reachBefore:span(n-1).size,minimum:dist[target],path:path.reverse(),generators:es.slice(0,n),allevidence:es.slice(0,16)};
 })();
console.log(JSON.stringify(result,(_,v)=>typeof v==="bigint"?String(v):v,2));
```

This is an exact comparison-grid calculation, not a construction of consecutive integers or a proof of #935.
