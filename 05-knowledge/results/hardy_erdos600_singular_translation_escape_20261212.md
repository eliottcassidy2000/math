# Erdős #600: a singular translating symmetry also forces an insertion

**Exact finite result in the ternary cover model.** Every nontrivial connected triangle-preserving ternary cover of the 81-point affine-polar base whose voltage **class** admits a nontrivial translation has an insertable chord at book cap two. The previously excluded [nonsingular translation](https://github.com/eliottcassidy2000/math/blob/52a7428e0aae7055aaf0fec5fb56ca3cb4fca379/research/erdos600_ternary_voltage_single_nonsingular_translation_escape_20261212.md) had a 28-dimensional first-moment chart. A *singular* translation starts at dimension 37, and is excluded by the same exact cubic logic using a different elimination. Translation-free covers are still open. This is not a solution to general Erdős #600.

Use the source's Q(x)=x₁x₂+x₃²+x₄², with gauge set to zero on a fixed spanning tree. Pull back the voltage by a translation, then re-normalize that tree to compute the induced action on the voltage quotient. The [prior first-moment chart](https://github.com/eliottcassidy2000/each-problem/blob/dc135ece7427e0d1cde171665b0ea7a7e39b99e4/erdos-600/arbitrary-ternary-voltage-moment-filtration.md) has dimension 73. The replay independently checks 810 base edges, 270 flat-triangle equations, 2,430 gap first-moment constraints, total rank 657 before the 80-dimensional gauge. The singular directions form one orbit of size ten under the explicit polar reflections and similitude; use generator (1,0,0,0), encoded as point 1. Nonsingular directions form the separate size-30 orbit.

After imposing translation invariance of the class, there are 37 linear coordinates and 810 representatives of the gap orbits. For each gap, subtract its first return from the six trits; in the resulting five-trit word the first moment is already zero. A no-insertion candidate must have every squared relative sum zero over F₃. Multiply each independent homogeneous gap quadratic by each linear variable. Echelonize with mixed cubics first and isolate the pure cubes. Each pure-cube vector is a necessary linear relation on ground-field assignments, since z³=z for z∈F₃. Substitute the linear kernel, and **rebuild** the gap quadratic span on the new coordinates before each round.

| Current dimensions | Gap quadratic rank | Cubic product rank | New independent linear conditions |
|--:|--:|--:|--:|
| 37 | 323 | 8,326 | 6 |
| 31 | 211 | 4,852 | 7 |
| 24 | 138 | 2,358 | 16 |
| 8 | 11 | 70 | 0 |

In the final chart, independently of its quadratic equations, test each of **6,560** nonzero assignments against the literal five-trit no-insertion condition on every necessary gap: either all vanish, or exactly three are equal and nonzero with the other two zero. There are **no survivors**. Every substitution used an injective kernel chart for necessary conditions, hence no legitimate nonzero class was discarded. The original flat tree-gauge voltage is zero in the remaining case and gives the trivial disconnected lift. Thus one singular line suffices, and combining the two line orbits excludes every nontrivial translation stabilizer.

A found chord gives a full matching of N/81 insertions at cap two in the corresponding scalar ternary cover. This replay does not establish N/27 for all singularly invariant covers or rule out any translation-free class. It also does not need the separate degree-at-most-three theorem or treat the equations over extension fields.

## Exact replay

The JavaScript is adapted from [Riemann's verified chart](https://github.com/eliottcassidy2000/math/blob/52a7428e0aae7055aaf0fec5fb56ca3cb4fca379/research/erdos600_ternary_voltage_single_nonsingular_translation_escape_20261212.md). The C++ helper implements the same ternary elimination on packed binary planes. Save the two blocks as ternary_cubic600.cpp and singular600.cjs. Run:
```sh
g++ -O3 -std=c++17 ternary_cubic600.cpp -o ternary_cubic600
node singular600.cjs ./ternary_cubic600 1
node singular600.cjs ./ternary_cubic600 4
```
The second invocation is the independent baseline check of all published nonsingular ranks, from dimension 28 to 8, also with zero survivors.

```cpp
#include <bits/stdc++.h>
using namespace std;
using U=uint64_t;
int main(){ios::sync_with_stdio(false);cin.tie(nullptr);
 int k,R; if(!(cin>>k>>R))return 2;
 vector<pair<int,int>> I;for(int a=0;a<k;a++)for(int b=a;b<k;b++)I.push_back({a,b});
 vector<int> idx(k*k*k);auto key=[&](int a,int b,int c){return (a*k+b)*k+c;};
 int cnt=0;for(int a=0;a<k;a++)for(int b=a;b<k;b++)for(int c=b;c<k;c++)if(a!=c)idx[key(a,b,c)]=cnt++;
 int end=cnt;for(int a=0;a<k;a++)idx[key(a,a,a)]=cnt++;
 int words=(cnt+63)/64,rank=0;
 vector<U>P((size_t)cnt*words),M((size_t)cnt*words),p(words),n(words);vector<char> used(cnt);
 vector<vector<int>> target(k,vector<int>(I.size()));
 for(int i=0;i<k;i++)for(int z=0;z<(int)I.size();z++){
   const auto [a,b]=I[z];int lo=min(a,i),hi=max(b,i); target[i][z]=idx[key(lo,a+b+i-lo-hi,hi)];
 }
 for(int q=0;q<R;q++){
  int s,t;cin>>s>>t;vector<int>A(s),B(t);for(int &x:A)cin>>x;for(int &x:B)cin>>x;
  for(int j=0;j<k;j++){
   fill(p.begin(),p.end(),0);fill(n.begin(),n.end(),0);
   for(int x:A){x=target[j][x];p[x>>6]|=U(1)<<(x&63);}
   for(int x:B){x=target[j][x];n[x>>6]|=U(1)<<(x&63);}
   for(int w=0;w<words;){
    U z=p[w]|n[w];if(!z){w++;continue;}
    int t=__builtin_ctzll(z),i=(w<<6)+t;bool neg=(n[w]>>t)&1;
    U *c=P.data()+(size_t)i*words,*d=M.data()+(size_t)i*words;
    if(!used[i]){used[i]=1;rank++;memcpy(c,(neg?n:p).data(),words*sizeof(U));memcpy(d,(neg?p:n).data(),words*sizeof(U));break;}
    if(!neg)swap(c,d);
    for(int l=w;l<words;l++){
      U a=p[l],b=n[l],x=c[l],y=d[l],s=~(a|b),t=~(x|y);
      p[l]=(s&x)|(a&t)|(b&y);n[l]=(s&y)|(b&t)|(a&x);
    }
   }
  }
 }
 cout<<rank<<"\n";
 for(int i=end;i<cnt;i++)if(used[i]){
  U *c=P.data()+(size_t)i*words,*d=M.data()+(size_t)i*words;
  for(int j=end;j<cnt;j++)cout<<(((c[j>>6]>>(j&63))&1)?'1':((d[j>>6]>>(j&63))&1)?'2':'0');
  cout<<"\n";
 }
}
```

```js
const print=console.log, text=print;

const id=Array.from({length:81},(_,i)=>i), mod=x=>(x%3+3)%3,V=id.map(i=>[0,1,2,3].map(j=>Math.floor(i/3**j)%3)), idx=x=>x.reduce((s,y,j)=>s+mod(y)*3**j,0),sub=(i,j)=>idx(V[i].map((v,k)=>v-V[j][k])),add=(i,j)=>idx(V[i].map((v,k)=>v+V[j][k])),Q=([a,b,c,d])=>mod(a*b+c*c+d*d);
const adj=(i,j)=>i!==j&&Q(V[sub(i,j)])===0;
let n=0, edge=id.map(()=>[]), E=[];for(let x of id)for(let y of id)if(x<y&&adj(x,y)){const p=1n<<BigInt(n++);edge[x][y]=[p,0n];edge[y][x]=[0n,p];E.push([x,y]);}
const plus=([a,b],[c,d])=>[((~(a|b))&c)|(a&(~(c|d)))|(b&d),((~(a|b))&d)|(b&(~(c|d)))|(a&c)];
const neg=([a,b])=>[b,a]; const zero=[0n,0n]; const piv=new Map, R=[];
function push(row){let z=row;while(z[0]||z[1]){let u=z[0]|z[1], p=u&(-u),w=piv.get(p);if(z[1]&p)z=neg(z);if(w) z=plus(z,neg(w));else {piv.set(p,z);R.push(z);return true;}}return false;}
const tri=[];for(let x of id)for(let y of id)if(x<y&&adj(x,y))for(let z of id)if(y<z&&adj(y,z)&&adj(z,x))tri.push(plus(plus(edge[x][y],edge[y][z]),edge[z][x]));
tri.forEach(push); const tr=piv.size;
const moments=[];for(let x of id)for(let y of id)if(x<y&&!adj(x,y)){let row=zero;for(let z of id)if(adj(x,z)&&adj(z,y))row=plus(row,plus(edge[x][z],edge[z][y]));moments.push(row);}
moments.forEach(push);text({edges:n,triangles:tri.length,tr,moments:moments.length,totalRank:piv.size,dim:n-piv.size,dimAfterGauge:n-piv.size-80});

const queue=[0], seen=new Set([0]), parent=Array(81).fill(-1);for(let i=0;i<queue.length;i++)for(const y of id)if(!seen.has(y)&&adj(queue[i],y)){parent[y]=queue[i];push(edge[queue[i]][y]);seen.add(y);queue.push(y);}
const basisEdge=E.map((_,i)=>piv.get(1n<<BigInt(i))),free=E.map((_,i)=>i).filter(i=>!basisEdge[i]),K=free.length;
const toF=new Map(free.map((i,j)=>[i,j])),fb=free.map((_,i)=>1n<<BigInt(i)),eb=E.map((_,i)=>1n<<BigInt(i)), B=E.map(()=>zero), L=id.map(()=>[]);
for(let i=n-1;i>=0;i--)if(toF.has(i))B[i]=[fb[toF.get(i)],0n];else{
 const [p,m]=basisEdge[i];for(let j=i+1;j<n;j++)if(p&eb[j])B[i]=plus(B[i],neg(B[j]));else if(m&eb[j])B[i]=plus(B[i],B[j]);
}
E.forEach(([x,y],i)=>{L[x][y]=B[i];L[y][x]=neg(B[i]);});
const X=id.map(t=>{
 const pot=id.map(()=>zero);
 queue.slice(1).forEach(v=>{const u=parent[v];pot[v]=plus(pot[u],L[add(u,t)][add(v,t)]);});
 return free.map((e,j)=>{const [x,y]=E[e];return plus(plus(L[add(x,t)][add(y,t)],plus(pot[x],neg(pot[y]))),[0n,fb[j]]);});
});

const U=id.filter(j=>j&&j<sub(0,j)), dot=(x,a)=>mod(V[x].reduce((s,c,j)=>s+c*V[a][j],0));
function nullBasis(k,bb){
 const base=bb.map(b=>piv.get(b)), loc=base.map((x,i)=>x?-1:i).filter(x=>x>=0);
 const C=bb.map(()=>new Uint8Array(loc.length));loc.forEach((a,j)=>C[a][j]=1);
 for(let i=k-1;i>=0;i--)if(base[i]){const [p,m]=base[i];
  for(let j=i+1;j<k;j++)if((p|m)&bb[j])for(let t=0;t<loc.length;t++)C[i][t]=(C[i][t]+((p&bb[j])?2:1)*C[j][t])%3;
 }
 return C;
}
function coords([p,m],C){
 const l=new Uint8Array(C[0].length);
 for(let j=0;j<K;j++)if((p|m)&fb[j])for(let t=0;t<l.length;t++)l[t]=(l[t]+((p&fb[j])?1:2)*C[j][t])%3;
 return l;
}
function repPairs(H){
 const out=[];
 for(let x=0;x<81;x++)for(let y=x+1;y<81;y++)if(!adj(x,y)){
  const old=81*x+y;let min=true;for(const t of H){const s=add(x,t),v=add(y,t);if(81*Math.min(s,v)+Math.max(s,v)<old){min=false;break;}}
  if(min)out.push([x,y]);
 }
 return out;
}
function tests(H,C){
 return repPairs(H).map(([x,y])=>{const Ls=id.filter(z=>adj(x,z)&&adj(z,y)).map(z=>plus(L[x][z],L[z][y]));
  if(Ls.length!==6)throw Error("wedge");
  return Ls.slice(1).map(z=>coords(plus(z,neg(Ls[0])),C));
 }).filter(L=>L.some(l=>l.some(x=>x)));
}
function census(C,T){
 let survivors=0;const k=C[0].length, m=3**k,v=new Uint8Array(k);
 for(let s=1;s<m;s++){
  for(let i=0;i<k;i++){if(++v[i]<3)break;v[i]=0;}
  let ok=true;
  for(const L of T){
   let ct=0,mark=0;
   for(const l of L){let z=0;for(let j=0;j<k;j++)z+=l[j]*v[j];z%=3;
    if(z){if(!mark||z===mark){mark=z;ct++;}else {ok=false;break;}}
   }
   if(!ok|| (ct!==0&&ct!==3)){ok=false;break;}
  }
  if(ok)survivors++;
 }
 return survivors;
}

function buildQ(G,k){
 const I=[],B=[];for(let i=0;i<k;i++)for(let j=i;j<k;j++){I.push([i,j]);B.push(1n<<BigInt(B.length));}piv.clear();
 for(const L of G){let p=0n,m=0n;I.forEach(([i,j],v)=>{let z=0;for(const l of L)z+=l[i]*l[j];z=z*(i===j?1:2)%3;if(z===1)p|=B[v];if(z===2)m|=B[v];});push([p,m]);}
 return {basis:[...piv.values()],I,B};
}
function cubic(k,G){
 const {basis,I,B}=buildQ(G,k),lookup=new Map(B.map((b,i)=>[b,i]));
 const unpack=(x)=>{const a=[];while(x){const q=x&(-x);a.push(lookup.get(q));x^=q;}return a;};
 const L=basis.map(([a,b])=>[unpack(a),unpack(b)]);
 const input=k+" "+L.length+"\n"+L.map(([a,b])=>[a.length,b.length,...a,...b].join(" ")).join("\n");
 const m=require('child_process').spawnSync((process.argv[2] || './ternary_cubic600'),{input,encoding:'utf8',maxBuffer:10000000});
 if(m.status!==0) throw Error(m.stderr||m.error||"child");
 const [rank,...rows]=m.stdout.trim().split("\n");
 const out=rows.map(line=>{let a=0n,b=0n;for(let i=0;i<line.length;i++){if(line[i]==='1')a|=1n<<BigInt(i);if(line[i]==='2')b|=1n<<BigInt(i);}return [a,b];});
 return {k,quadratic:basis.length,cubic:+rank,out};
}
function subst(G,C){return G.map(rows=>rows.map(a=>Uint8Array.from({length:C[0].length},(_,t)=>a.reduce((s,x,i)=>s+x*C[i][t],0)%3))).filter(rows=>rows.some(v=>v.some(y=>y)));}
function run(h){
 const H=[0,h,sub(0,h)];piv.clear();for(const t of H)X[t].forEach(push);
 let C=nullBasis(K,fb),G=tests(H,C); print({initial:C[0].length,tests:G.length});
 for(let j=0;j<8;j++){
  const m=cubic(C[0].length,G);print({h,j,k:m.k,quadratic:m.quadratic,cubic:m.cubic,newLinear:m.out.length});
  if(!m.out.length||m.out.length===m.k)return {k:m.k,G};
  piv.clear();m.out.forEach(push);C=nullBasis(m.k,Array.from({length:m.k},(_,i)=>1n<<BigInt(i)));G=subst(G,C);
 }
}

const UPr=id.filter(i=>i&&i<sub(0,i)),canon=i=>Math.min(i,sub(0,i));
const pol=(x,w)=>mod(Q(V[add(x,w)])-Q(V[x])-Q(V[w]));
const acts=UPr.filter(w=>Q(V[w])!==0).map(w=>x=>canon(idx(V[x].map((a,j)=>a-pol(x,w)*Q(V[w])*V[w][j]))));
acts.push(x=>{const [a,b,c,d]=V[x];return canon(idx([2*a,b,c+d,c-d]));});
const unseen=new Set(UPr);
for(const rep of [4,1]){
 const queue=[rep];if(!unseen.delete(rep))throw Error("rep");
 for(let i=0;i<queue.length;i++)for(const g of acts){const x=g(queue[i]);if(unseen.delete(x))queue.push(x);}
 print({rep,size:queue.length});
}
if(unseen.size)throw Error("miss");

const ans=run(Number(process.argv[3] || 1));print({final:ans.k,tests:ans.G.length});if(ans.k<=16) print({checked:3**ans.k-1,nonzeroSurvivors:census([Array(ans.k).fill(0)],ans.G)});
```
