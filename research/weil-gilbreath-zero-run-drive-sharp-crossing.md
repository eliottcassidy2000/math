# Sharp Gilbreath strip crossing times from bounded zero runs

The [exact arbitrary-drive decoder](https://github.com/eliottcassidy2000/abstract-structures/blob/bf40b40fb9cd87b0170d3f71ccf677e26d342e67/abstract-concepts/gilbreath-dyadic-stride-drive-exact-crossing-decoder.md) takes a given binary boundary drive w. Here an adversary can choose that drive subject only to having **at least one 1 in every L consecutive boundary positions**. Let m be the number of binary sites to the right of the heavy site (strip width m+1), initially of value M≥2, and set P=M−1. Then:

- For **any width**, if L is at least the largest gap between successive submasks of m, the latest possible first binary entry is exactly **(m+L)P updates**.
- When m is a positive power of two and L divides m, there is also an exact formula even for L<m. Write P−1=q(m/L)+u, 0≤u<m/L. The latest entry is **(2q+1)m+(u+1)L**.
- In the dyadic case L∤m with L<m, the naive minimum pulse density 1/(2L) is strictly too low. For example at m=8,L=3 the exact minimum long-run density is **3/17**, not 1/6; for M=17 the latest entry is **96 updates**.

None of these bounds proves the boundary zero-run hypothesis for actual consecutive primes.

## The integer footprint of a Pascal pulse

From the earlier strip recurrence, w(t)=XOR_(s⊆m) r(t+s), where r is the binary read immediately to the right of the heavy site, and a pulse r=1 lowers that site by one until its first binary entry. Every binary r is realizable by its first m readings and the boundary defined by that expression. Write S={s≥0: s is a binary submask of m}, in increasing order s₀,…,s_h. A pulse at read address x can supply a 1 in a drive window starting at any t in the union of the integer intervals [x−s−L+1,x−s], one for each s∈S. XOR cancellation can only remove such contributions. The number of possible window starts hit by a pulse is at most

    C = L + sum_(i=1..h) min(L,s_i−s_(i−1)).

The first H reads contain every dependency of the q=max(0,H−m−L+1) drive windows starting at 0,…,q−1. Each window requires some pulse, so the minimum read weight is at least ceil(q/C). If L≥max_i(s_i−s_(i−1)), this is floor(H/(m+L)). For m=0 use C=L and empty maximum zero. Equality at every horizon follows by setting r=1 exactly at indices congruent to m+L−1 modulo m+L. The shifted drive positions in one period are distinct; their circular gaps are the successive submask gaps and the closing gap L. Therefore the drive satisfies the zero-run restriction and the Pth pulse is at the update asserted above. This counts full footprints, not just their number of summands. The [Pascal prefix archive](https://github.com/eliottcassidy2000/math/blob/4c4a0b12a8dc85a46e695035be03c7ae0cf8ed52/05-knowledge/results/nemenyi_gilbreath_pascal_prefix_minimum_constant_drive_exact_20261212.md) supplies the constant-drive precursor.

## Dividing the dyadic stride

For dyadic m>0, the two input points are t and t+m. If L divides m, divide the read indices into consecutive length-L blocks. In any complete drive block k, a pulse must occur in read block k or k+m/L. In a prefix of B complete read blocks this is exactly the vertex-cover constraint on disjoint paths along residues modulo h=m/L. A path on l vertices needs floor(l/2) occupied read blocks and therefore at least that many pulses. Simultaneous equality is attained by putting one pulse in the last slot of alternating read blocks along each path, with the first block of each residue left empty. The resulting drive has 1 precisely at the last position of each length-L block, and partial trailing read blocks cost no extra pulse. Counting the Pth occupied position gives the stated formula.

## A strict nondivisor penalty and an exact small clock

For L≤m let e_t=sum_(j=t..t+L−1)(r(j)+r(j+m))−1. Then e_t≥0. A stretch of k consecutive zeros of e forces exactly one drive 1 in each of those windows, and r(j)+r(j+m)=w(j) on their union of length k+L−1: the absence of excess rules out any cancellation. Sliding shows that w has one active residue modulo L throughout that union. If k≥2m+1, there is an active j with j−m and j+m both in the union. When L∤m these latter positions are inactive. They force r(j)=r(j+m)=0, a contradiction. Thus among q complete windows at least floor(q/(2m+1)) contribute excess. Each read pulse pays for at most 2L incidences, so

    minimum pulses >= ceil((q+floor(q/(2m+1)))/(2L)),

yielding density at least (m+1)/(L(2m+1)), strictly stronger than 1/(2L).

For the residual small cases, keep the last m read bits and the number of trailing zero drive bits (<L). Appending a read bit produces the corresponding XOR drive bit and costs the appended bit. Finite shortest-path distances give exact prefix minima, starting with the weight of the initial m bits; any legal finite prefix extends by forcing subsequent drive bits to be 1. Long-run minima equal the minimum cycle mean of this finite graph, computed by [Karp's theorem](https://www2.eecs.berkeley.edu/Pubs/TechRpts/1977/Archive/ERL-m-77-47.pdf). At (m,L)=(8,3) the cycle with 1 at residues {0,3,6} modulo 17 attains the exact computed minimum. The [prime-five flat-tape clock](https://github.com/eliottcassidy2000/math/blob/cc962e5be6760a2fff7c553c133f6963253be37f/research/weil-gilbreath-flat-sixth-row-five-wheel-rigidity.md) also separates a finite state from its integer cost, but here the cost is a pulse, not actual prime-gap data.

## Exact replay

```js
const pop=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
function best(m,L,H){
 let best=H;
 for(let x=0;x<1<<H;x++){
  let z=0,ok=true;for(let t=0;t+m<H;t++){const v=(x>>t^x>>(t+m))&1;z=v?0:z+1;if(z===L){ok=false;break;}}
  if(ok)best=Math.min(best,pop(x));
 }
 return best;
}
function divFormula(m,L,H){
 const h=m/L,B=Math.floor(H/L);let k=0;
 for(let j=0;j<h;j++)k+=Math.floor(Math.max(0,1+Math.floor((B-1-j)/h))/2);
 return k;
}
function disjointFormula(m,L,H){
 const T=m+L;return Math.floor(H/T);
}
let exact=0,ineq=0;
for(const m of [1,2,4,8])for(let L=1;L<=10;L++)for(let H=0;H<=14;H++){
 const v=best(m,L,H);
 if(L>=m){if(v!==disjointFormula(m,L,H))throw Error(["long",m,L,H,v]);exact++;}
 else if(m%L===0){if(v!==divFormula(m,L,H))throw Error(["div",m,L,H,v]);exact++;}
 else {
  const q=Math.max(0,H-m-L+1), bound=Math.ceil((q+Math.floor(q/(2*m+1)))/(2*L));
  if(v<bound)throw Error(["strict",m,L,H,v,bound]);ineq++;
 }
}
if(exact!==525||ineq!==75)throw Error("dyadic prefix census");
let allWidths=0;
for(let m=0;m<=8;m++){
 const S=Array.from({length:m+1},(_,s)=>s).filter(s=>(s&m)===s),
       G=Math.max(0,...S.slice(1).map((s,j)=>s-S[j]));
 for(let L=Math.max(1,G);L<=10;L++)for(let H=0;H<=14;H++){
  let ans=H;
  for(let x=0;x<1<<H;x++){
   let z=0,ok=true;
   for(let i=0;i+m<H;i++){let w=0;for(const s of S)w^=x>>(i+s)&1;z=w?0:z+1;if(z===L){ok=false;break;}}
   if(ok)ans=Math.min(ans,pop(x));
  }
  if(ans!==Math.floor(H/(m+L)))throw Error(["all widths",m,L,H,ans]);
  allWidths++;
 }
}
console.log({exact,ineq,allWidths});

function mean(m,L){
 const NV=(1<<m)*L, high=1<<(m-1), mm=(1<<m)-1, e=Array.from({length:NV},()=>[]);
 for(let a=0;a<=mm;a++)for(let z=0;z<L;z++)for(let b=0;b<2;b++){
  const v=(+(!!(a&high)))^b, nz=v?0:z+1;if(nz===L)continue;e[a*L+z].push([((a<<1|b)&mm)*L+nz,b]);}
 let ix=0,ind=new Int32Array(NV).fill(-1),low=new Int32Array(NV),on=new Uint8Array(NV),stk=[],cc=[];
 function tar(s){ind[s]=low[s]=ix++;on[s]=1;stk.push(s);for(const [v] of e[s]){if(ind[v]<0){tar(v);low[s]=Math.min(low[s],low[v]);}else if(on[v])low[s]=Math.min(low[s],ind[v]);}
 if(low[s]===ind[s]){let x,b=[];do{x=stk.pop();on[x]=0;b.push(x);}while(x!==s);cc.push(b);}}
 for(let s=0;s<NV;s++)if(ind[s]<0)tar(s);
 let ans=[Infinity,1];
 for(const C of cc){
  const n=C.length;if(n===1&&!e[C[0]].some(([v])=>v===C[0]))continue;
  const idx=new Int32Array(NV).fill(-1);for(let x=0;x<n;x++)idx[C[x]]=x;
  const EE=C.map(s=>e[s].filter(([v])=>idx[v]>=0).map(([v,w])=>[idx[v],w]));
  const d=[new Int32Array(n).fill(1000000)];d[0][0]=0;
  for(let k=1;k<=n;k++){let p=new Int32Array(n).fill(1000000),r=d[k-1];for(let v=0;v<n;v++)if(r[v]<1000000)for(const [u,b] of EE[v])if(r[v]+b<p[u])p[u]=r[v]+b;d.push(p);}
  for(let v=0;v<n;v++)if(d[n][v]<1000000){
   let hi=[-1,1];for(let k=0;k<n;k++)if(d[k][v]<1000000){let a=d[n][v]-d[k][v],b=n-k;if(a*hi[1]>hi[0]*b)hi=[a,b];}
   if(hi[0]*ans[1]<ans[0]*hi[1])ans=hi;
  }
 }
 const gcd=(a,b)=>b?gcd(b,a%b):a;const g=gcd(...ans);return ans.map(x=>x/g);
}
if(mean(8,3).join(",")!=="3,17")throw Error("cycle slope");
function pulseTimeline(m,L,H){
 const S=1<<m, top=1<<(m-1),V=L*S, max=H+1, out=[0];let d=new Int32Array(V).fill(max);
 for(let a=0;a<S;a++)d[a*L]=pop(a);
 for(let n=1;n<=m;n++)out.push(0);
 for(let n=m+1;n<=H;n++){const D=new Int32Array(V).fill(max);
  for(let a=0;a<S;a++)for(let z=0;z<L;z++)for(let b=0;b<2;b++){
   const zz=(+(!!(a&top))^b)?0:z+1;if(zz===L)continue;
   const j=((a<<1|b)&(S-1))*L+zz;D[j]=Math.min(D[j],d[a*L+z]+b);
  }
  d=D;out.push(Math.min(...d));
 }
 return out;
}
const ex=[...Array(17).keys()].flatMap(a=>[...Array(17).keys()].filter(b=>b>a).flatMap(b=>[...Array(17).keys()].filter(c=>c>b).map(c=>[a,b,c])));
let witness=ex.find(t=>Array.from({length:17},(_,j)=>j).every(j=>[0,1,2].some(l=>t.includes((j+l)%17)!==t.includes((j+l+8)%17))));
if(witness.join(",")!=="0,3,6"||pulseTimeline(8,3,100).findIndex(k=>k>=16)!==96)throw Error("width-nine optimum");
```
