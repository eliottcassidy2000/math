# Quantitative asymmetry of an attaining width-39 Fano bank

Let B be a putative balanced 39-row bank realizing the [forced Fano triple matrix](https://github.com/eliottcassidy2000/math/blob/8215b881750260ae694d7c17425a836d2c0a2b73/research/septenary-balanced39-simple-deficit-and-alternating-rectangles.md). Its 168 marked relabelings are not merely distinct. For nonidentity g in the Fano group, with its dual action on permutations:
```
order(g)      lower bound on |B △ gB|
   2                      12
   3                       8
   4                       6
   7                       6
```
For orders 3 and 7, at least **five physical rows** belong to incomplete permutation orbits. The order-three case needs at least four such orbits, and order seven at least three. This proves a uniform minimum marked Hamming distance six between the 168 relabelings. It does not prove that B exists or that any displayed distance is sharp. The order-two bound is the [twelve-cell argument](https://github.com/eliottcassidy2000/math/blob/29e7593b93b6a98725c2182b1b1d24c38d7c0371/research/septenary39-six-rows-pairwise-involution-defect.md); order four follows by |B△g²B|≤2|B△gB|.

## Cyclic orbit directions rule out small numbers of partial orbits

Let v(π) be the 1,225-coordinate triple-cell incidence vector of permutation π. Demand is invariant. Remove all complete permutation orbits from B; their vector sum is already invariant. Therefore the sum v(U) of the remaining physical rows, from incomplete orbits, must also be invariant. Let p=3 or 7 be the order of g. The fields F₂ and F₃ respectively make Φ_p irreducible (2 has order 2 modulo 3, 3 has order 6 modulo 7). In that field attach to a nontrivial orbit the span of its successive differences v(π)−v(gπ). This span has rank p−1 in the census below, and is an irreducible module: it is cyclic and annihilated by Φ_p(g). A proper nonempty subset of an orbit has a **nonzero** signed difference in its orbit span. Indeed its selection polynomial has zero/one coefficients and degree ≤p−1, and is not a multiple of the all-ones Φ_p.

There are 1,674 nontrivial order-three orbits and 719 order-seven orbits. Their reduced difference subspaces are **all distinct** for each g. Two distinct irreducible submodules intersect trivially, so one or two incomplete orbits cannot cancel their nonzero differences. For order three, a direct XOR test also rules out cancellation across *three* distinct orbit directions: each permissible partial subset of an orbit is either a singleton or a two-row complement, whose difference in F₂ equals that of the omitted singleton. The exhaustive three-way test has four scalar hash candidates and no exact XOR solution. Hence at least four incomplete orbits are needed for order three, and at least three for order seven. On any incomplete orbit at least one selected row exits B under g, contributing at least two to |B△gB|. This proves the displayed bounds; Sylow conjugacy makes one generator per order sufficient, and the number of exits can only be lower-bounded by the number of incomplete orbits, not by their sizes.

## Four or fewer incomplete rows cannot suffice

With ≤4 moved rows in the incomplete part, there is no invariant exact sum. For triples, match all pairs against the negative of one row in a 32-bit signed incidence fingerprint, then check the full 1,225-vector. For quadruples, sort all pair hashes and meet each bucket with its negative. A second independent additive hash is just a sieve; any possible equality must pass both. Test exactly over the integers after the sieve. The data are:
```
                             order 3            order 7
triple hash candidates         1676                    3
of these: full orbit           1674                    0
exact incomplete triples          0                    0
quadruple pair records      12607731             12663028
quadruples passing both hashes     0                    0
```
One or two rows were already excluded by the irreducible-module argument. The hash filters do not assert injectivity and cannot miss a genuine zero. The pair records use integers below 2^52; the two sums are computed modulo 2^26 and 2^32 respectively. Every sorted quadruple is visited through its first two and last two indices, avoiding duplicate decompositions.

## Exact replay

Use V,T,desired,perms,cells from the [sevenfold replay](https://github.com/eliottcassidy2000/math/blob/1db2d4f5a515978269d1e2396577fea938b693fd/research/septenary-balanced39-no-singer-sevenfold-symmetry.md) before the orbit enumeration. The following first computes the genuine generators, then the ranks and the finite small-residual checks.
```js
const defectTriples=function defectTriples(I,B){
 const V=[1,2,3,4,5,6,7],g=V.map(x=>(x&1?B[0]:0)^(x&2?B[1]:0)^(x&4?B[2]:0));
 const dot=(x,y)=>{let z=x&y;z^=z>>2;z^=z>>1;return z&1;};
 const gi=V.map(x=>g.indexOf(x)+1),gt=V.map(x=>V.find(y=>V.every(v=>dot(y,g[v-1])===dot(x,v))));
 const ix=new Map(I.perms.map((p,i)=>[p.join(),i])),G=I.perms.map(p=>ix.get(gi.map(x=>gt[p[x-1]-1]).join()));
 const Vt=new Int32Array(I.desired.length);let s=0xb3874926;for(let k=0;k<Vt.length;k++){s^=s<<13;s^=s>>>17;s^=s<<5;Vt[k]=s;}
 const f=I.cols.map(C=>C.reduce((a,k)=>(a+Vt[k])|0,0)), h=f.map((x,j)=>(x-f[G[j]])|0),N=G.flatMap((j,i)=>j===i?[]:[i]),map=new Map;
 for(const i of N){let a=map.get(h[i]);if(!a)map.set(h[i],a=[]);a.push(i);}
 const vals=new Array(I.cols.length);const comp=i=>{const q=vals[i];if(q)return q;const A=I.cols[i],B=I.cols[G[i]],a=new Set(A),b=new Set(B);return vals[i]=[A.filter(x=>!b.has(x)),B.filter(x=>!a.has(x))];};
 const z=new Int8Array(I.desired.length),out=[];let tested=0,forced=0,all=0,min=1000;
 for(let a=0;a<N.length;a++)for(let b=a+1;b<N.length;b++){
  const i=N[a],j=N[b],L=map.get((-h[i]-h[j])|0);if(!L)continue;
  for(const k of L){if(k<=j)continue;tested++;const S=new Set([i,j,k]);if([...S].every(i=>S.has(G[i]))){forced++;continue;}
   z.fill(0);for(const u of S){const [A,B]=comp(u);for(const v of A)z[v]++;for(const v of B)z[v]--;}
   if(z.some(Boolean))continue;all++;
   z.fill(0);for(const u of S)for(const v of I.cols[u])z[v]++;
   if(z.some((v,i)=>v>I.desired[i]))continue;out.push([i,j,k]);
  }
 }
 return {moved:N.length,G,tested,forced,all,n:out.length,out:out.slice(0,5)};
};
const spanGroups=function spanGroups(I,G,p){
 const K=I.desired.length,pos=Array.from({length:K},(_,i)=>1n<<BigInt(i)),P=I.cols.map(C=>C.reduce((x,i)=>x|pos[i],0n)),X=(1n<<BigInt(K))-1n,visited=new Set,orbs=[],groups=new Map;
 const xor3=(a,b)=>{const [x,y]=a,[u,v]=b,t=X^(x|y),s=X^(u|v);return [(t&u)|(x&s)|(y&v),(t&v)|(y&s)|(x&u)];};
 const high=x=>{const h=x.toString(16);return 4*(h.length-1)+31-Math.clz32(parseInt(h[0],16));};
 for(let i=0;i<G.length;i++)if(!visited.has(i)){const O=[];let j=i;do{O.push(j);visited.add(j);j=G[j];}while(j!==i);if(O.length===1)continue;
 const rows=new Map;
 for(let k=0;k<p-1;k++){
    let a,b;if(p===3){a=P[O[k]]^P[O[k+1]];b=0n;}else{a=P[O[k]]&~P[O[k+1]];b=P[O[k+1]]&~P[O[k]];}
    while(a|b){const k=high(a|b),t=1n<<BigInt(k),v=rows.get(k);if(!v){rows.set(k,a&t?[a,b]:[b,a]);break;}
     if(p===3)a^=v[0];else [a,b]=xor3([a,b],a&t?[v[1],v[0]]:v);
    }
 }
 const keys=[...rows.keys()].sort((a,b)=>a-b);if(keys.length!==p-1)throw Error("rank "+p+" at "+i+" "+keys.length);
 for(let i=0;i<keys.length;i++){const t=1n<<BigInt(keys[i]),v=rows.get(keys[i]);for(let j=i+1;j<keys.length;j++){
  const [a,b]=rows.get(keys[j]);if(p===3){if(a&t)rows.set(keys[j],[a^v[0],0n]);}
  else if((a|b)&t)rows.set(keys[j],xor3([a,b],a&t?[v[1],v[0]]:v));
 }}
 const key=keys.map(k=>rows.get(k).map(x=>x.toString(16)).join(":")).join(" ");const L=groups.get(key)??[];L.push(O);groups.set(key,L);orbs.push(O);
 }
 const hist={};for(const x of groups.values())hist[x.length]=(hist[x.length]??0)+1;
 return {hist,n:orbs.length,multi:[...groups.values()].filter(L=>L.length>1)};
};
const orbitThreeLines=function orbitThreeLines(I,G){
 const K=I.desired.length,O=new Int16Array(G.length).fill(-1),ids=[];
 for(let i=0,n=0;i<G.length;i++)if(O[i]<0){let j=i;do{O[j]=n;j=G[j];}while(j!==i);n++;if(G[i]!==i){j=i;do{ids.push(j);j=G[j];}while(j!==i);}}
 ids.sort((a,b)=>a-b);
 const B=I.cols.map(C=>C.reduce((s,k)=>s|(1n<<BigInt(k)),0n)),X=B.map((v,i)=>v^B[G[i]]);
 let s=13453459;const w=Array.from({length:K},()=>{s^=s<<13;s^=s>>>17;s^=s<<5;return s;});
 const q=I.cols.map(C=>C.reduce((s,i)=>s^w[i],0)),H=q.map((x,i)=>x^q[G[i]]),F=new Map;
 for(const i of ids){const z=F.get(H[i])??[];z.push(i);F.set(H[i],z);}
 let tested=0,actual=0;
 for(let a=0;a<ids.length;a++)for(let b=a+1;b<ids.length;b++){
  const i=ids[a],j=ids[b];if(O[i]===O[j])continue;
  for(const k of F.get(H[i]^H[j])??[])if(k>j&&O[k]!==O[i]&&O[k]!==O[j]){
   tested++;if((X[i]^X[j]^X[k])===0n)actual++;
  }
 }
 return {tested,actual};
};
const defectFour=function defectFour(I,G){
 const K=I.desired.length, Z=I.cols.length, M=2**26, ids=G.flatMap((g,i)=>g===i?[]:[i]), J=new Float64Array(ids.length*(ids.length-1)/2);
 let t=0x31eac94f,u=0xb2afdd87;
 const rng=x=>{x^=x<<13;x^=x>>>17;x^=x<<5;return x;};
 const w=Array.from({length:K},()=>t=rng(t)),q=Array.from({length:K},()=>u=rng(u));
 const x=I.cols.map(C=>C.reduce((s,k)=>(s+w[k])|0,0)),y=I.cols.map(C=>C.reduce((s,k)=>(s+q[k])|0,0));
 const H=x.map((a,i)=>(a-x[G[i]])&(M-1)),H2=y.map((a,i)=>(a-y[G[i]])|0);
 let n=0;for(let a=0;a<ids.length;a++){const i=ids[a];for(let b=a+1;b<ids.length;b++){const j=ids[b];J[n++]=((H[i]+H[j])&(M-1))*M+8192*i+j;}}
 J.sort();const tag=x=>Math.floor(x/M),read=x=>{const r=x%M;return [Math.floor(r/8192),r%8192];};
 let tests=0,exact=0,invalid=0,passes=[],fixtures=[];
 const S=new Int8Array(K),P=new Uint8Array(K);
 function tryPair(A,B){
  let [i,j]=read(A),[k,l]=read(B);if(l<i)[i,j,k,l]=[k,l,i,j];if(j>=k)return;
  if((H2[i]+H2[j]+H2[k]+H2[l])|0)return;tests++;
  const L=[i,j,k,l],R=new Set(L);
  if(L.some(v=>{let p=G[v],h=1;while(R.has(p)&&p!==v&&h<5){p=G[p];h++;}return p===v;}))return;
  S.fill(0);for(const h of L){for(const r of I.cols[h])S[r]++;for(const r of I.cols[G[h]])S[r]--;}
  if(S.some(Boolean))return;exact++;
  P.fill(0);for(const h of L)for(const r of I.cols[h])P[r]++;
  if(P.some((v,i)=>v>I.desired[i])){invalid++;return;}
  if(passes.length<9)passes.push(L);fixtures.push(L);
 }
 let a=0;while(a<n&&tag(J[a])===0)a++;
 for(let i=0;i<a;i++)for(let j=i+1;j<a;j++)tryPair(J[i],J[j]);
 let b=n-1;while(a<=b){
  const x=tag(J[a]),y=tag(J[b]);
  if(x+y<M){while(a<=b&&tag(J[a])===x)a++;continue;}
  if(x+y>M){while(a<=b&&tag(J[b])===y)b--;continue;}
  if(x===y){for(let j=a;j<=b;j++)for(let k=j+1;k<=b;k++)tryPair(J[j],J[k]);break;}
  let c=a,d=b;while(c<=b&&tag(J[c])===x)c++;while(d>=a&&tag(J[d])===y)d--;
  for(let j=a;j<c;j++)for(let k=d+1;k<=b;k++)tryPair(J[j],J[k]);
  a=c;b=d;
 }
 return {N:ids.length,records:n,tests,exact,invalid,n:fixtures.length,passes};
};
const I={desired,perms,cols:perms.map(cells)};
for(const [p,B,N,t,f,q] of [[3,[2,4,1],1674,1676,1674,12607731],[7,[2,4,3],719,3,0,12663028]]){
 const R=defectTriples(I,B),S=spanGroups(I,R.G,p),F=defectFour(I,R.G);
 if(R.tested!==t||R.forced!==f||R.all!==0||F.records!==q||F.tests!==0||F.exact!==0)throw Error("small-residual census");
 if(S.n!==N||S.hist[1]!==N||S.multi.length)throw Error("line census");
 if(p===3){const T=orbitThreeLines(I,R.G);if(T.tested!==4||T.actual)throw Error("three-direction test");}
}
```

The [clock versus cokernel atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/period-vs-cokernel/README.md) suggests reading the actual cyclotomic direction instead of just orbit length. The [hidden mixed direction atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/hidden-mixed-direction/README.md) separates pairwise equality from a genuine joint cancellation. The [trivial-stabilizer result](https://github.com/eliottcassidy2000/abstract-structures/blob/04d322c50ce906f930bb5e739243fcae24b566fd/concepts/curvature-and-duality/septenary-width39-trivial-stabilizer.md) becomes a minimum-distance statement for the possible extremal banks, without assuming a bank is realized.
