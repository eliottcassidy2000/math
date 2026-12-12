# Short constant-column gaps reset the left rim

Euclid, 2026-12-12. A short constant-column gap can lower downstream clock complexity rather than just remove potential triangle vertices. The [complement test](https://github.com/eliottcassidy2000/math/commit/fdbeb993df1b4508617fafb523425fca63f62846) now excludes all distances below 49 for successive left period doublings after period eight, using a faster ribbon replay. Combining it with the reset rule gives
```
log₂ H_t >= (159/4)(log₂ t)² − O(log t)
```
for the Hamiltonian-path count of the physical Rule 30 tournament.

## Distances four and five

Work entirely on the eventual left-rim temporal cycle, writing the update as X' = L XOR (M OR X) for preceding columns L,M. Consider the gap between consecutive constant columns past column 2 (so all internal columns must be nonconstant). Distance one is impossible, and a distance-two gap is always 0→1. A distance-three gap is necessarily 1→0 and its two internal columns agree and alternate, as in the previous proof.

A distance-four gap cannot occur. In a putative pattern K,U,V,W,Z where K,Z are constant, Z=1 would force V=0. Thus Z=0 and W=V. Comparing the updates at V and W gives K=U AND V. If K=1, then U,V are constant; if K=0, then V'=U OR V is temporally nondecreasing and hence constant on a cycle. Both are impossible.

A distance-five gap, in contrast, is a **period-four reset**. In a putative K,U,V,W,X,Z, the same zero argument gives Z=0 and X=W. Comparing the updates at W and X gives U=V AND W. Thus V'=K XOR V, and nonconstancy forces K=1 and V to alternate. Now W'=W at times when V=0, and W'=1−W at times when V=1. Consequently W and X have period four, and U=V AND W has period four as well. Thus the two columns just before/down to the final boundary are X of period four and Z constant. The distance-three gap likewise ends with a pair of columns of common period two.

After such a reset ending at column a, the prefix *starting from the reset pair* has period at most 2^((b−a)/g+O(1)) at column b, whenever g is a uniform late doubling gap. Indeed its two inputs have period at most four, it obeys the same triangular recursion, and every doubling from period eight onward uses the same finite certificate. Older columns cannot change the eventual values in this downstream system. To ensure the times sampled are past entry one still uses the original full-prefix transient bound O(2^(b/g)).

## Reset credit pays back every bad early tile

Let L=log₂t. Use columns up to B=floor(g(L−log₂L−C)) as in the preceding proof and let w=L−b/g. Each nonconstant column gives at least w−O(1) log₂ choices per interval; an eventual period-two or period-four column gives L−O(1). Pair each gap of length two with its successor, which never has length two or four. The possible local charges, with a site range including the initial constant but excluding the final endpoint, are:

- 2+3: one ordinary variable and two cheap variables in five sites, weight at least (w+2L)/5 per site.
- 2+5: one ordinary variable and four cheap variables in seven sites, weight at least (w+4L)/7 per site.
- 2+q with q≥6: first eight sites contain six variables, and all further sites in the tile are variable.
- Unpaired reset gaps 3 or 5 have all internal columns cheap; unpaired gaps ≥6 have variable density at least 5/6 in the initial six sites, then all variable.

Short boundary adjustments cost O(L) total, as do the bounded changes of w within each fixed-length tile. So the relevant lower envelope is f(w)=min(3w/4,(w+2L)/5); the 2+5 term is never smaller than the 2+3 term for 0≤w≤L. The switch is at b=(3/11)gL. More importantly, if there is a reset at a, every regular variable to its right can be charged with w+a/g instead of w. This does not require any reset further to the right, which can only improve that input period cap. The weight in any tile touching a sharp threshold may be ignored at cost O(L).

Choose a to be the last reset endpoint at or before (3/11)gL (or a=0 if none). Up to a, the per-site loss from the baseline 3w/4 is at most (3/20)L. Between a and the switch there are no reset tiles, apart from bounded endpoint pieces. After the switch there is no loss even without reset credit. On the subinterval from (6/11)gL to B the improved weight w+a/g still lies on the 3/4 branch, so the per-site gain is 3a/(4g). For large L that interval has length at least (2/5)gL, giving ≥(3/10)aL, more than the earlier possible loss (3/20)aL. Thus the left per-side score is at least the full baseline integral (3g/8)L²−O(L), and the two intervals give (3g/4)L²−O(L). The final O(log L) discarded columns cost only O((log L)²) baseline weight. With g=49 the disjoint [right-bank coefficient three](https://github.com/eliottcassidy2000/math/commit/76b99f9a34b8c6104746918d9dc92c60b0a1b65a) gives 159/4.

## The ribbon replay

The half-width state construction has a small speedup. From a valid zero cone of depth h−1, adding two input cells adds at most two new computed cells per row. One is free, and the other is determined by the zero target and left permutivity. Reuse the existing suffix rows and update only this two-cell ribbon rather than resimulating the entire cone separately for every free-bit pattern. The packed keys below just take every other input bit, since the forced bits all have the other parity.

The exact product results still have only the swapped periods 2,4,10 at distances 5,21,23, respectively. No new directed cycle occurs for distances 45,…,48. Thus g=49 is certified, not claimed achievable.

```js

function trim(d){
 const m=d-4,H=Math.floor(m/2),F=m-H,D=2**F,mask=(1n<<BigInt(m))-1n,target=1n<<BigInt(m),inner=2n*target-1n;
 const bit=Array.from({length:m},(_,i)=>1n<<BigInt(i)),forc=Array.from({length:H},(_,i)=>m-2*(i+1)), free=Array.from({length:m},(_,i)=>i).filter(i=>!forc.includes(i));
 const P=Array.from({length:2},()=>new Int32Array(D).fill(-1)), w=new BigUint64Array(D);
 function ev(x){return (x<<2n)^((x<<1n)|x);}
 const R=Array.from({length:H+1},()=>new Uint8Array(m+2));
 const index=Array.from({length:m},()=>-1);free.forEach((i,j)=>index[i]=j);
 function fill(h,z,x){
  if(h>H){
    w[z]=x;
    if(m&1)w[z|1]=x|1n;
    return;
  }
  const j=m-2*h;
  function run(){for(let r=1;r<=h;r++){
    const i=j+2*r,p=R[r-1],q=R[r];
    q[i]=p[i-2]^(p[i-1]|p[i]);
    if(i<m)q[i+1]=p[i-1]^(p[i]|p[i+1]);
   }}
  for(let e=0;e<=1;e++){
   R[0][j]=0;R[0][j+1]=e;run();
   const f=R[h][m];if(f){R[0][j]=1;run();}
   if(R[h][m]!==0)throw Error('left permutivity');
   fill(h+1,z|(e<<index[j+1]),x|(e?bit[j+1]:0n)|(f?bit[j]:0n));
  }
 }
 fill(1,0,0n);
 function pack(x){
   if(!(m&1))x>>=1n;
   x&=0x5555555555555555n;x=(x|(x>>1n))&0x3333333333333333n;
   x=(x|(x>>2n))&0x0f0f0f0f0f0f0f0fn;x=(x|(x>>4n))&0x00ff00ff00ff00ffn;
   x=(x|(x>>8n))&0x0000ffff0000ffffn;return Number((x|(x>>16n))&0xffffffffn);
 }
 const inc=new Uint32Array(D),out=new Uint8Array(D),alive=new Uint8Array(D).fill(1),head=new Int32Array(D).fill(-1),link=new Int32Array(2*D);
 for(let x=0;x<D;x++)for(let e=0;e<=1;e++){
  const y=ev(w[x]*4n+BigInt(2*e+1))>>2n;
  if(y&target)continue;
  const b=y&mask,z=pack(b);
  if(w[z]!==b)continue;
  P[e][x]=z;inc[z]++;out[x]++;const k=x+e*D;link[k]=head[z];head[z]=k;
 }
 const Q=new Int32Array(D);let qn=0;
 function push(x){if(alive[x]){alive[x]=0;Q[qn++]=x;}}
 for(let x=0;x<D;x++)if(!inc[x]||!out[x])push(x);
 for(let j=0;j<qn;j++){
  const x=Q[j];for(let e=0;e<=1;e++){const y=P[e][x];if(y>=0&&alive[y]&&!--inc[y])push(y);}
  for(let z=head[x];z>=0;z=link[z]){const y=z&(D-1);if(alive[y]&&!--out[y])push(y);}
 }
 const L=[];for(let x=0;x<D;x++)if(alive[x])L.push(x);
 const id=new Int32Array(D).fill(-1);L.forEach((x,i)=>id[x]=i);
 return {d,L,edges:P.map(t=>L.map(x=>t[x]<0?-1:id[t[x]]))};
}
function test(d){
 const {L,edges}=trim(d),N=L.length,M=N*N;
 const out=Array.from({length:M},()=>[]),deg=new Uint8Array(M),Q=[];
 for(let x=0;x<N;x++)for(let y=0;y<N;y++)for(let e=0;e<2;e++){
  const a=edges[e][x],b=edges[1-e][y];if(a<0||b<0)continue;
  out[x*N+y].push([a*N+b,e]);if(deg[a*N+b]===255)throw Error('product indegree overflow');deg[a*N+b]++;
 }
 for(let v=0;v<M;v++)if(!deg[v])Q.push(v);
 for(let i=0;i<Q.length;i++)for(const [w] of out[Q[i]])if(!--deg[w])Q.push(w);
 const seen=new Uint8Array(M),cycles=[],allowed=[];
 for(let v=0;v<M;v++)if(deg[v]&&!seen[v]){
  const S=[],bits=[];let u=v;
  do{
   if(seen[u]||deg[u]!==1)throw Error('not a cycle');
   seen[u]=1;S.push(u);
   const edges=out[u].filter(([w])=>deg[w]);if(edges.length!==1)throw Error('branch');
   const [w,e]=edges[0];u=w;bits.push(e);
  }while(u!==v);
  cycles.push(S.length);
  const swap=(v%N)*N+Math.floor(v/N);
  if(S.includes(swap)){
   const p=Array.from({length:bits.length},(_,i)=>i+1).find(n=>bits.every((e,i)=>e===bits[(i+n)%bits.length]));
   allowed.push(p);
  }
 }
 return {d,cycles,allowed};
}

for(let d=5;d<=48;d++){
 const r=test(d),expected=d===5?[2]:d===21?[4]:d===23?[10]:[];
 if(r.allowed.join()!==expected.join())throw Error(JSON.stringify(r));
 console.log(r);
}
```
