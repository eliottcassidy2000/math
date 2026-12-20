# Sharp confined transfer onsets for the deeper cap-nine wheels

[Littlewood's cycle census](https://github.com/eliottcassidy2000/math/blob/47e8879133a42d6409b46f619c0ea5b55ac3d035/research/littlewood-gilbreath-depth-four-five-sharp-large-prime-amplitudes.md) gives the leading densities, and [Euclid's doubled residue register](https://github.com/eliottcassidy2000/abstract-structures/blob/a753ca29c86711704c24765b7a229fb368fd6509/abstract-concepts/gilbreath-depth-four-exact-two-lap-transfer.md) gives a uniform onset bound 2070 at depth four. The exact earliest uniform onset is **382**, and depth five has onset **142** on both 66-state components. On the 18-state component the formula holds at every compatible displacement, including zero. These are for walks confined to one 105-wheel component before any added prime restrictions.

Let T=210 at depth four and T=105 at depth five. Let a=22,19,18 for the 162-, 66-, and 18-state components respectively. For a named source and target, lift the target by its terminal residue mod T after displacement D. Assign charge a*g−105 to an edge of half-gap g. Compute Q, the least charge from the source to that lifted target via a vertex on a zero-charge T-cycle. Above the onset the exact optimal appended-cell count is (aD−Q)/105. Increasing D by T increases this count by 44, 19, or 18, respectively.

| Component | Critical lifted states | Charge range Q | Last disagreement | Onset |
|---|---:|---:|---:|---:|
| d=4, 162 states | 128 of 324 | −326 to 795 | 381 | 382 |
| d=5, each 66-state component | 45 of 66 | −198 to 486 | 141 | 142 |
| d=5, 18 states | 18 of 18 | −291 to 291 | none | 0 |

The depth-four last disagreement is from (31;2,3,7,8) to (97;1,8,7,8) at D=381: the exact best count is 75, not the eventual 74. At D+210 the count is 118, so the actual increase at that exception is 43. At depth five one last exception is from (16;6,9,6,9,3) to (52;3,9,6,9,6): displacement 141 is unreachable even though its affine count is 23; displacement 246 is reachable with 42. Include infeasible displacements (count minus infinity) when stating the uniform d=5 onset. The 66-state components are reversals and give the same aggregate data.

## Finite-to-infinite certificate

Compute lexicographic shortest paths by packing (integer charge, displacement) with multiplier 10000. There is no negative-charge cycle by the cited census. With positive displacement on every nonempty cycle, minimizers are simple paths; even two such paths have displacement at most 2*323*9<10000. The packed comparison is thus exact; no floating-point approximation is used. An outgoing edge plus its shortest return with packed cost T detects that vertex's membership in a zero-charge T-cycle. The simple-cycle census ensures every critical vertex passes this test. Minimize the sum of charges through those vertices to get Q.

Independently compute the exact finite-displacement optimum by appending one of the edges (every gap 1 through 9). Compare with the affine formula through displacement 850 for all compatible endpoint pairs. To extend, a whole block of nine consecutive displacement arrays with N(D+T)=N(D)+aT/105 is enough: the next array depends only on the preceding nine, and adding the constant commutes with each max. The finite check covers such a block at the claimed onset, and at the last displayed disagreement the next period already follows the formula, so the transfer fails there. Hence the reported onsets are sharp.

```js
function wheel(d){
 const B=10**d,mod=x=>(x%105+105)%105,unit=x=>![3,5,7].some(p=>x%p===0),D=a=>{while(a.length>1)a=a.slice(1).map((v,i)=>Math.abs(v-a[i]));return a[0]};
 const G=new Map();function walk(r,a,k){if(a.length===d){const v=D(a);if(v%3)return;let to=[];for(let b=1;b<=9;b++)if(unit(r+b)){const u=D([...a.slice(1),b]);if(u%3===0&&u!==v)to.push([mod(r+b)*B+(k%(B/10))*10+b,b])}G.set(r*B+k,to);return}for(let b=1;b<=9;b++)if(unit(r+b))walk(mod(r+b),[...a,b],k*10+b)}
 for(let r=0;r<105;r++)if(unit(r))walk(r,[],0);
 const idx=new Map,low=new Map,stack=[],set=new Set,comps=[];let t=0;function dfs(x){idx.set(x,t);low.set(x,t++);stack.push(x);set.add(x);for(const [y]of G.get(x)){if(!idx.has(y)){dfs(y);low.set(x,Math.min(low.get(x),low.get(y)))}else if(set.has(y))low.set(x,Math.min(low.get(x),idx.get(y)))}if(low.get(x)===idx.get(x)){let y,L=[];do{y=stack.pop();set.delete(y);L.push(y)}while(y!==x);if(L.length>1)comps.push(L.sort((a,b)=>a-b))}}
 for(const x of G.keys())if(!idx.has(x))dfs(x);return {G,comps,B}
}
function transfer(d,wheel){const {G,comps,B}=wheel(d),out=[];
for(const P of comps){const a=d===4?22:P.length===18?18:19,T=d===4?210:105,L=T/105,C=P.flatMap(x=>Array.from({length:L},(_,j)=>x+j*105*B)),m=C.length,n=P.length,ix=new Map(C.map((x,i)=>[x,i])),I=new Map(P.map((x,j)=>[x,j])),J=10000,INF=1e12;
const F=Array.from({length:m},(_,i)=>{let x=new Float64Array(m);x.fill(INF);x[i]=0;return x});
const E=C.map((x,i)=>{const r=Math.floor(x/B);return G.get(x%(105*B)).flatMap(([y,b])=>{const t=ix.get(((r+b)%T)*B+y%B);if(t==null)return [];let v=(a*b-105)*J+b;F[i][t]=Math.min(F[i][t],v);return [[t,b,v]]})});
for(let k=0;k<m;k++)for(let i=0;i<m;i++)if(F[i][k]<INF/2)for(let j=0;j<m;j++)if(F[k][j]<INF/2){const v=F[i][k]+F[k][j];if(v<F[i][j])F[i][j]=v}
const crit=E.map((r,i)=>r.some(([j,b,v])=>v+F[j][i]===T)?i:-1).filter(i=>i>=0);
const hs=P.map(x=>F[ix.get(x)]).map(row=>C.map((_,j)=>Math.min(...crit.map(k=>row[k]+F[k][j]))));let maxWitness=0,last=-1,pair=null,min=1e9,max=-1e9,pen={},unreach=0;
const e=P.map(x=>G.get(x).filter(([y])=>I.has(y)).map(([y,g])=>[I.get(y),g]));
const Dmax=850;
for(let i=0;i<n;i++){
const dp=Array.from({length:Dmax+1},()=>new Int16Array(n).fill(-30000));dp[0][i]=0;
for(let D=0;D<=Dmax;D++){for(let j=0;j<n;j++){
const val=dp[D][j];if(val>=0)for(const [t,g] of e[j])if(D+g<=Dmax)dp[D+g][t]=Math.max(dp[D+g][t],val+1);
const r=Math.floor(P[j]/B), start=Math.floor(P[i]/B);if(((start+D)%105)!==r)continue;
const j2=ix.get(((start+D)%T)*B+P[j]%B), x=hs[i][j2], q=Math.floor(x/J),w=x-q*J;maxWitness=Math.max(maxWitness,w);min=Math.min(min,q);max=Math.max(max,q);
if(D===((Math.floor(C[j2]/B)-start+T)%T)){const p=q-Math.floor(F[ix.get(P[i])][j2]/J);pen[p]=(pen[p]||0)+1;}
if(val!==((a*D-q)/105)&&D>last){last=D;pair={s:P[i],t:P[j],D,actual:val,forecast:(a*D-q)/105,q}}
}}
}
if(last>=Dmax-T-9)throw Error("not enough");
out.push({d,n,a,T,critical:crit.length,maxWitness,last,pair,min,max,pen});
}return out}
const rows=[...transfer(4,wheel),...transfer(5,wheel)];
if(String(rows.map(r=>r.last))!=='381,141,141,-1')throw Error('transient');
console.log(rows);
```

This isolates the within-component connector costs for the large-extra-prime laws. It does not yet include the added prime's entry and exit exclusions or assert that an extremal path is realized by actual primes.
